///|
/// Result of a full-rank weighted least-squares solve.
struct FitResult {
  spectrum : Spectrum
  weighted_rms : Double
  rank : Int32
  diagonal_ratio : Double
}

///|
pub fn FitResult::spectrum(self : FitResult) -> Spectrum {
  self.spectrum
}

///|
pub fn FitResult::weighted_rms(self : FitResult) -> Double {
  self.weighted_rms
}

///|
pub fn FitResult::rank(self : FitResult) -> Int32 {
  self.rank
}

///|
/// Smallest/largest absolute QR diagonal, a diagnostic, not a matrix condition number.
pub fn FitResult::diagonal_ratio(self : FitResult) -> Double {
  self.diagonal_ratio
}

///|
/// For a finite binary64 x, return (m, s) with x = m * 2^(s-1074).
/// Keep the shift separate so the product needs only two 53-bit operands.
fn fit_parts(x : Double) -> (@bigint.BigInt, Int32) {
  let bits = x.abs().reinterpret_as_int64()
  let exponent = (bits >> 52).to_int()
  let fraction = bits & 0x000fffffffffffffL
  let m = if exponent == 0 { fraction } else { fraction + 0x0010000000000000L }
  (
    @bigint.BigInt::from_int64(if x < 0.0 { -m } else { m }),
    @cmp.maximum(0, exponent - 1),
  )
}

///|
/// Sum before dividing. Normalizing each weight by the maximum, or even
/// rounding each product once, can erase a signal recovered by cancellation.
/// With <=4096 rows the exact product sum needs at most 4208 bits. Only weighted
/// means (global or by direction) take this path; QR stays in Double.
fn group_offset(
  indices : Array[Int32],
  values : Array[Double],
  weights : Array[Double],
  anchor : Double,
) -> (Double, Double) {
  let mut total = @bigint.BigInt::from_int(0)
  let mut sum = total
  for i in indices {
    let (w, ws) = fit_parts(weights[i])
    let (v, vs) = fit_parts(values[i])
    total += w << ws
    sum += (w * v) << (ws + vs)
  }
  if anchor != 0.0 {
    let (base, shift) = fit_parts(anchor)
    sum -= (total * base) << shift
  }
  if sum.is_zero() {
    return (0.0, 1.0)
  }
  // sum / total is in units of 2^-1074. Carry a common binary boost for
  // very small means through coefficient normalization or the QR solve.
  let magnitude = sum.abs()
  let boost = anchor == 0.0 &&
    magnitude.bit_length() - total.bit_length() < 1074 - 256
  let n = if boost { magnitude << 512 } else { magnitude }
  // Find the binary64 spacing in those units, clamped to one for subnormals.
  let top = n.bit_length() - total.bit_length()
  let shift = if top <= 52 {
    0
  } else if n < total << top {
    top - 53
  } else {
    top - 52
  }
  let denominator = total << shift
  let (q, r) = n.div_rem(denominator)
  let twice = r << 1
  let mantissa = q.to_int64()
  let rounded = if twice > denominator ||
    (twice == denominator && (mantissa & 1L) != 0L) {
    mantissa + 1L
  } else {
    mantissa
  }
  let offset = @math.scalbn(rounded.to_double(), shift - 1074)
  (
    if sum.compare_int(0) < 0 {
      -offset
    } else {
      offset
    },
    if boost {
      0x1.0p512
    } else {
      1.0
    },
  )
}

///|
/// Minimize sum_i weights[i]*(f(direction[i])-values[i])^2.
/// Dense solver is deliberately limited to degree<=12 and at most 4096 rows.
/// Zero weights are permitted and ignored after finite-data validation.
/// Negative/nonfinite weights and rank deficiency are errors.
/// rank_tolerance is relative to the first pivot and must lie in [1.0e-15,1.0e-2].
pub fn fit_weighted(
  degree : Int32,
  directions : Array[Direction],
  values : Array[Double],
  weights : Array[Double],
  rank_tolerance~ : Double = 1.0e-12,
) -> Result[FitResult, HarmonicError] {
  if degree < 0 || degree > 12 {
    return Err(InvalidInput("dense fitting supports degrees 0..12"))
  }
  let cols = (degree + 1) * (degree + 1)
  let rows = directions.length()
  if rows < cols || rows > 4096 {
    return Err(InvalidInput("fit needs (degree+1)^2..4096 rows"))
  }
  if values.length() != rows {
    return Err(ShapeMismatch(rows, values.length()))
  }
  if weights.length() != rows {
    return Err(ShapeMismatch(rows, weights.length()))
  }
  if !finite(rank_tolerance) ||
    rank_tolerance < 1.0e-15 ||
    rank_tolerance > 0.01 {
    return Err(InvalidInput("invalid relative QR rank tolerance"))
  }
  let mut max_weight = 0.0
  let active_indices : Array[Int32] = []
  let mut largest = 0.0
  let mut smallest = 1.0
  let mut min_weight = 1.7976931348623157e308
  for i = 0; i < rows; i = i + 1 {
    if !finite(values[i]) || !finite(weights[i]) || weights[i] < 0.0 {
      return Err(InvalidInput("fit data or weights invalid"))
    }
    if weights[i] > 0.0 {
      active_indices.push(i)
      max_weight = @cmp.maximum(max_weight, weights[i])
      let magnitude = values[i].abs()
      largest = @cmp.maximum(largest, magnitude)
      if magnitude != 0.0 {
        smallest = @cmp.minimum(smallest, magnitude)
      }
      min_weight = @cmp.minimum(min_weight, weights[i])
    }
  }
  if max_weight == 0.0 {
    return Err(SingularSystem(0))
  }
  // Zero-weight observations have no role in scaling, QR, rank or residuals.
  // Keep validating them above so NaN/Inf input policy is unchanged.
  let active_rows = active_indices.length()
  if active_rows < cols {
    return Err(SingularSystem(active_rows))
  }
  // A subnormal mean may round away before conversion to the DC
  // coefficient, and rounding the prediction changes the residual too.
  // Keep a common binary scale through centering, QR and RMS. Leave
  // room for QR amplification and never scale an inactive observation.
  let mut data_scale = if largest < 0x1.0p400 &&
    (smallest < 0x1.0p-512 || min_weight / max_weight < 0x1.0p-512) {
    0x1.0p512
  } else {
    1.0
  }
  let sqrt_max_weight = max_weight.sqrt()
  let mut difference_overflows = false
  // A single heaviest row is not invariant under splitting a measurement.
  // Use the exact weighted sum for the origin, and only center a cluster:
  // the RMS displacement must be small compared with its mean. Do not
  // add an offset back to recover the DC-only answer after cancellation.
  let (mean, mean_scale) = group_offset(active_indices, values, weights, 0.0)
  let mut anchor = mean * (data_scale / mean_scale)
  let mut spread = 0.0
  let mut mass = 0.0
  let matrix : Array[Array[Double]] = []
  let rhs : Array[Double] = []
  let row_weights : Array[Double] = []
  for i in active_indices {
    // sqrt(w/max_w) can underflow before sqrt; this order retains tiny rows.
    let w = weights[i].sqrt() / sqrt_max_weight
    if degree > 0 {
      let row = real_basis(degree, directions[i]).unwrap()
      for j = 0; j < cols; j = j + 1 {
        row[j] = row[j] * w
      }
      matrix.push(row)
    }
    row_weights.push(w)
    if anchor != 0.0 {
      // An opposite outlier can overflow subtraction even if its
      // weighted contribution is negligible. Compare at half scale.
      let y = values[i] * data_scale
      let delta = y - anchor
      let relative = if finite(delta) {
        delta * w / anchor
      } else {
        difference_overflows = true
        (0.5 * y - 0.5 * anchor) * w / (0.5 * anchor)
      }
      spread += relative * relative
      mass += w * w
    }
  }
  if spread > 0.25 * mass {
    anchor = 0.0
  }
  // Only scale the raw observations if subtracting the origin needs it.
  // A large observation may cancel exactly within its direction group.
  if anchor != 0.0 && difference_overflows {
    anchor *= 0.125
    data_scale = 0.125
  }
  let values = if data_scale == 1.0 {
    values
  } else {
    Array::makei(rows, fn(i) {
      if weights[i] == 0.0 {
        0.0
      } else {
        values[i] * data_scale
      }
    })
  }
  let rows = active_rows
  if degree == 0 {
    let offset = if anchor == 0.0 {
      mean * (data_scale / mean_scale)
    } else {
      group_offset(active_indices, values, weights, anchor).0
    }
    let dc = mean * (4.0 * @math.PI).sqrt() * (data_scale / mean_scale)
    let spectrum = match Spectrum::new(0, [dc]) {
      Ok(result) => result
      Err(error) => return Err(error)
    }
    return finish_fit(
      spectrum,
      1.0,
      directions,
      values,
      active_indices,
      weights,
      sqrt_max_weight,
      anchor,
      Some(offset),
      data_scale,
    )
  }
  // Identical basis rows have one fitted value. Their within-group
  // scatter is constant in the objective, but large opposite observations
  // can swamp the signal if transformed separately by Householder steps.
  // Keep the original matrix, weights, pivot test and residual observations.
  let groups : Map[
    ((Double, Double, Double, Double), (Int32, Int32, Int32, Int32)),
    Array[Int32],
  ] = Map([])
  let offsets = Array::make(directions.length(), 0.0)
  for i in active_indices {
    let d = directions[i]
    let key = if d.st == 0.0 {
      ((0.0, d.ct, 1.0, 0.0), (0, 0, 0, 0))
    } else {
      ((d.st, d.ct, d.cp, d.sp), (d.st_exp, d.ct_exp, d.cp_exp, d.sp_exp))
    }
    match groups.get(key) {
      Some(indices) => indices.push(i)
      None => groups[key] = [i]
    }
  }
  let scales = Array::make(directions.length(), 1.0)
  let mut rhs_scale = 1.0
  let mut large_offset = false
  for _, indices in groups {
    let (offset, k) = if indices.length() == 1 {
      (values[indices[0]] - anchor, 1.0)
    } else {
      group_offset(indices, values, weights, anchor)
    }
    // Use the same scale for a singleton and a group with that mean.
    // Large opposing observations can prevent the initial data boost but
    // cancel in the groups; protect the remaining signal before weighting.
    if k > 1.0 || (offset != 0.0 && offset.abs() < 0x1.0p-256) {
      rhs_scale = 0x1.0p512
    }
    if k == 1.0 && offset.abs() >= 0x1.0p400 {
      large_offset = true
    }
    for i in indices {
      offsets[i] = offset
      scales[i] = k
    }
  }
  // A common RHS scale preserves relative weights and the original rank
  // criterion. As with data_scale, leave headroom for QR amplification.
  if large_offset {
    rhs_scale = 1.0
  }
  let mut value_scale = 0.0
  for i in 0..<rows {
    let j = active_indices[i]
    let weighted = offsets[j] * (rhs_scale / scales[j]) * row_weights[i]
    rhs.push(weighted)
    value_scale = @cmp.maximum(value_scale, weighted.abs())
  }
  if value_scale == 0.0 {
    value_scale = 1.0
  }
  for i = 0; i < rows; i = i + 1 {
    rhs[i] = rhs[i] / value_scale
  }
  let permutation = Array::make(cols, 0)
  for j = 0; j < cols; j = j + 1 {
    permutation[j] = j
  }
  let mut first_pivot = 0.0
  let mut min_pivot = 0.0
  for k = 0; k < cols; k = k + 1 {
    // Recompute trailing column norms instead of subtracting nearly equal squared norms.
    let mut pivot = k
    let mut best = -1.0
    for j = k; j < cols; j = j + 1 {
      let mut squared = 0.0
      let mut tail = 0.0
      for i = k; i < rows; i = i + 1 {
        let term = matrix[i][j] * matrix[i][j]
        tail += sum_error(squared, term)
        squared += term
      }
      squared += tail
      if squared > best {
        best = squared
        pivot = j
      }
    }
    let norm = best.sqrt()
    if k == 0 {
      first_pivot = norm
      min_pivot = norm
    }
    if norm <= rank_tolerance * first_pivot || norm == 0.0 {
      return Err(SingularSystem(k))
    }
    min_pivot = @cmp.minimum(min_pivot, norm)
    if pivot != k {
      for i = 0; i < rows; i = i + 1 {
        let temp = matrix[i][k]
        matrix[i][k] = matrix[i][pivot]
        matrix[i][pivot] = temp
      }
      let temp = permutation[k]
      permutation[k] = permutation[pivot]
      permutation[pivot] = temp
    }
    // Put a large element at the head of the reflector. A tiny leading
    // weight paired with a huge observation would otherwise subtract two
    // huge RHS values to recover the much smaller projected signal.
    let mut leader = k
    for i in (k + 1)..<rows {
      if matrix[i][k].abs() > matrix[leader][k].abs() {
        leader = i
      }
    }
    if leader != k {
      let row = matrix[k]
      matrix[k] = matrix[leader]
      matrix[leader] = row
      let y = rhs[k]
      rhs[k] = rhs[leader]
      rhs[leader] = y
    }
    let alpha = if matrix[k][k] >= 0.0 { -norm } else { norm }
    let vector = Array::make(rows - k, 0.0)
    for i = k; i < rows; i = i + 1 {
      vector[i - k] = matrix[i][k]
    }
    vector[0] = vector[0] - alpha
    let mut squared = 0.0
    let mut tail = 0.0
    for v in vector {
      tail += sum_error(squared, v * v)
      squared += v * v
    }
    let beta = 2.0 / (squared + tail)
    for j = k + 1; j < cols; j = j + 1 {
      let mut dot = 0.0
      let mut correction = 0.0
      for i = k; i < rows; i = i + 1 {
        let term = vector[i - k] * matrix[i][j]
        correction += sum_error(dot, term)
        dot += term
      }
      dot += correction
      for i = k; i < rows; i = i + 1 {
        matrix[i][j] = matrix[i][j] - beta * dot * vector[i - k]
      }
    }
    let mut dot = 0.0
    let mut correction = 0.0
    for i = k; i < rows; i = i + 1 {
      let term = vector[i - k] * rhs[i]
      correction += sum_error(dot, term)
      dot += term
    }
    dot += correction
    for i = k; i < rows; i = i + 1 {
      rhs[i] = rhs[i] - beta * dot * vector[i - k]
    }
    matrix[k][k] = alpha
    for i = k + 1; i < rows; i = i + 1 {
      matrix[i][k] = 0.0
    }
  }
  let solution = Array::make(cols, 0.0)
  for k = cols - 1; k >= 0; k = k - 1 {
    let mut sum = rhs[k]
    for j = k + 1; j < cols; j = j + 1 {
      sum = sum - matrix[k][j] * solution[j]
    }
    solution[k] = sum / matrix[k][k]
  }
  // Bound the temporary spectrum using the actual QR solution, not just
  // the origin. The centered DC can overflow before the origin is restored.
  // At L<=12, Cauchy-Schwarz and the addition theorem bound a prediction by
  // 169/sqrt(4*pi) < 48 times the largest coefficient. Reserve six bits for
  // evaluations and compute residuals in the same units; rescale only once.
  let mut headroom = 1.0
  for c in solution {
    if c.abs() * value_scale / rhs_scale >= 0x1.0p1018 {
      headroom = 0x1.0p-6
      break
    }
  }
  let coefficients = Array::make(cols, 0.0)
  let amplitude = value_scale * headroom
  for j = 0; j < cols; j = j + 1 {
    coefficients[permutation[j]] = solution[j] * amplitude / rhs_scale
  }
  let values = if headroom == 1.0 {
    values
  } else {
    values.map(v => v * headroom)
  }
  let spectrum = match Spectrum::new(degree, coefficients) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  finish_fit(
    spectrum,
    min_pivot / first_pivot,
    directions,
    values,
    active_indices,
    weights,
    sqrt_max_weight,
    anchor * headroom,
    None,
    data_scale * headroom,
  )
}

///|
fn finish_fit(
  spectrum : Spectrum,
  diagonal_ratio : Double,
  directions : Array[Direction],
  values : Array[Double],
  active_indices : Array[Int32],
  weights : Array[Double],
  sqrt_max_weight : Double,
  anchor : Double,
  constant : Double?,
  data_scale : Double,
) -> Result[FitResult, HarmonicError] {
  // Scaled sum-of-squares (LASSQ) avoids squaring tiny/huge residuals.
  // Keep a common binary boost while products are small. Each weighted
  // difference may round to zero even though their joint RMS is nonzero.
  let mut boost = 0x1.0p512
  let mut residual_scale = 0.0
  let mut squared_error = 0.0
  let mut total_weight = 0.0
  for i in 0..<active_indices.length() {
    let original = active_indices[i]
    let (prediction, observation) = match constant {
      Some(offset) => (offset, values[original] - anchor)
      None =>
        match spectrum.evaluate(directions[original]) {
          Ok(value) => (value, values[original] - anchor)
          Err(error) => return Err(error)
        }
    }
    // A normalized square root can be smaller than the normal range.
    // Boost its numerator *before* division and carry the inverse scale
    // on the residual. The true squared weight then rounds to zero.
    let root = weights[original].sqrt()
    let w = root / sqrt_max_weight
    let (multiplier, scale) = if w < 0x1.0p-1022 {
      (root * 0x1.0p64 / sqrt_max_weight, 0x1.0p-64)
    } else {
      (w, 1.0)
    }
    let difference = prediction - observation
    // A difference can overflow even though the weighted RMS is finite.
    let (raw, factor) = if finite(difference) {
      (difference.abs(), 1.0)
    } else {
      let peak = @cmp.maximum(prediction.abs(), observation.abs())
      (peak, (prediction / peak - observation / peak).abs())
    }
    if boost != 1.0 && raw * w >= 1.0 {
      residual_scale /= boost
      boost = 1.0
    }
    let magnitude = raw * scale * (multiplier * boost)
    if magnitude > 0.0 {
      if magnitude > residual_scale {
        let ratio = residual_scale / magnitude
        squared_error = factor * factor + squared_error * ratio * ratio
        residual_scale = magnitude
      } else {
        let ratio = magnitude / residual_scale * factor
        squared_error = squared_error + ratio * ratio
      }
    }
    total_weight = total_weight + w * w
  }
  // Divide before rescaling: the norm can overflow even when RMS is finite.
  let weighted_rms = residual_scale *
    (squared_error / total_weight).sqrt() /
    boost
  if !finite(weighted_rms / data_scale) {
    return Err(InvalidInput("fit residual overflow"))
  }
  // Evaluate residuals before adding the DC component back. The degree-zero
  // path already constructed its spectrum directly from the weighted mean.
  let restored = if constant is None && anchor != 0.0 {
    let dc = (spectrum.mean() + anchor) * (4.0 * @math.PI).sqrt()
    match spectrum.with_coefficient(0, 0, dc) {
      Ok(result) => result
      Err(error) => return Err(error)
    }
  } else {
    spectrum
  }
  Ok({
    spectrum: if data_scale == 1.0 {
      restored
    } else {
      match restored.scale(1.0 / data_scale) {
        Ok(s) => s
        Err(e) => return Err(e)
      }
    },
    weighted_rms: weighted_rms / data_scale,
    rank: spectrum.size(),
    diagonal_ratio,
  })
}
