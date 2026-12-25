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
  let mut anchor = 0.0
  let mut active_rows = 0
  for i = 0; i < rows; i = i + 1 {
    if !finite(values[i]) || !finite(weights[i]) || weights[i] < 0.0 {
      return Err(InvalidInput("fit data or weights invalid"))
    }
    // A deterministic high-confidence origin for fitting small variations.
    if weights[i] > max_weight ||
      (weights[i] == max_weight && values[i] < anchor) {
      max_weight = weights[i]
      anchor = values[i]
    }
    if weights[i] > 0.0 {
      active_rows = active_rows + 1
    }
  }
  if max_weight == 0.0 {
    return Err(SingularSystem(0))
  }
  // Zero-weight observations have no role in scaling, QR, rank or residuals.
  // Keep validating them above so NaN/Inf input policy is unchanged.
  if active_rows < cols {
    return Err(SingularSystem(active_rows))
  }
  let matrix : Array[Array[Double]] = []
  let rhs : Array[Double] = []
  let active_indices : Array[Int32] = []
  let row_weights : Array[Double] = []
  let sqrt_max_weight = max_weight.sqrt()
  let mut value_scale = 0.0
  for i = 0; i < rows; i = i + 1 {
    if weights[i] == 0.0 {
      continue
    }
    // sqrt(w/max_w) can underflow before sqrt; this order retains tiny rows.
    let w = weights[i].sqrt() / sqrt_max_weight
    if degree > 0 {
      let row = real_basis(degree, directions[i]).unwrap()
      for j = 0; j < cols; j = j + 1 {
        row[j] = row[j] * w
      }
      matrix.push(row)
    }
    // Center only clustered data. Test the weighted displacement, so an
    // insignificant outlier cannot spoil the precision of the dominant rows.
    let delta = values[i] - anchor
    if !finite(delta) || delta.abs() * w > anchor.abs() * 0.5 {
      anchor = 0.0
    }
    active_indices.push(i)
    row_weights.push(w)
  }
  let rows = active_rows
  for i in 0..<rows {
    let weighted = (values[active_indices[i]] - anchor) * row_weights[i]
    rhs.push(weighted)
    value_scale = @cmp.maximum(value_scale, weighted.abs())
  }
  if value_scale == 0.0 {
    value_scale = 1.0
  }
  if degree == 0 {
    let divisor = if value_scale > 1.0e304 { 4096.0 } else { 1.0 }
    let mut sum = 0.0
    let mut correction = 0.0
    let mut total = 0.0
    for index in 0..<rows {
      let original = active_indices[index]
      let weight = weights[original] / max_weight
      let centered = values[original] - anchor
      let term = if weight < 2.2250738585072014e-308 {
        centered * row_weights[index] / divisor * row_weights[index]
      } else {
        centered * weight / divisor
      }
      correction += sum_error(sum, term)
      sum += term
      total += weight
    }
    let offset = (sum + correction) / total * divisor
    let mean = anchor + offset
    let spectrum = match Spectrum::new(0, [mean * (4.0 * @math.PI).sqrt()]) {
      Ok(result) => result
      Err(error) => return Err(error)
    }
    return finish_fit(
      spectrum,
      1.0,
      directions,
      values,
      active_indices,
      row_weights,
      anchor,
      Some(offset),
    )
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
  let coefficients = Array::make(cols, 0.0)
  for j = 0; j < cols; j = j + 1 {
    coefficients[permutation[j]] = solution[j] * value_scale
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
    row_weights,
    anchor,
    None,
  )
}

///|
fn finish_fit(
  spectrum : Spectrum,
  diagonal_ratio : Double,
  directions : Array[Direction],
  values : Array[Double],
  active_indices : Array[Int32],
  row_weights : Array[Double],
  anchor : Double,
  constant : Double?,
) -> Result[FitResult, HarmonicError] {
  // Scaled sum-of-squares (LASSQ) avoids squaring tiny/huge residuals.
  // Apply sqrt(weight) before subtracting, so a tiny positive weight can
  // still make a huge observation's residual representable.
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
    let w = row_weights[i]
    let predicted = prediction * w
    let observed = observation * w
    let difference = predicted - observed
    // A single difference may overflow although its mean square is finite.
    // Represent that difference as magnitude * factor without forming it.
    let (magnitude, factor) = if finite(difference) {
      (difference.abs(), 1.0)
    } else {
      let magnitude = @cmp.maximum(predicted.abs(), observed.abs())
      (magnitude, (predicted / magnitude - observed / magnitude).abs())
    }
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
  let weighted_rms = residual_scale * (squared_error / total_weight).sqrt()
  if !finite(weighted_rms) {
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
    spectrum: restored,
    weighted_rms,
    rank: spectrum.size(),
    diagonal_ratio,
  })
}
