///|
/// A streaming weighted projection accumulator, with compensated sums per coefficient.
/// Weights represent solid-angle quadrature, not statistical confidence weights.
/// Arbitrary samples do not imply exact orthogonality; use fit_weighted for regression.
struct ProjectionAccumulator {
  degree : Int32
  sums : Array[Double]
  corrections : Array[Double]
  // Separate exponent for tiny products, independent of the main sum.
  tiny_sums : Array[Double]
  tiny_corrections : Array[Double]
  mut weight : Double
  mut weight_correction : Double
  mut samples : Int32
}

///|
pub fn ProjectionAccumulator::new(
  degree : Int32,
) -> Result[ProjectionAccumulator, HarmonicError] {
  let count = match coefficient_count(degree) {
    Ok(n) => n
    Err(e) => return Err(e)
  }
  Ok({
    degree,
    sums: Array::make(count, 0.0),
    corrections: Array::make(count, 0.0),
    tiny_sums: Array::make(count, 0.0),
    tiny_corrections: Array::make(count, 0.0),
    weight: 0.0,
    weight_correction: 0.0,
    samples: 0,
  })
}

///|
/// Add one finite sample with nonnegative solid angle. On error, state remains unchanged.
pub fn ProjectionAccumulator::push(
  self : ProjectionAccumulator,
  direction : Direction,
  value : Double,
  weight : Double,
) -> Result[Unit, HarmonicError] {
  if !finite(value) || !finite(weight) || weight < 0.0 {
    return Err(InvalidInput("invalid weighted projection sample"))
  }
  if self.samples == 2_147_483_647 {
    return Err(InvalidInput("projection sample counter overflow"))
  }
  // The constant factor is 1/sqrt(4*pi). A product beyond four times the
  // Double range cannot give a finite DC term, but a smaller overflow can.
  let product = value * weight
  if value != 0.0 && weight != 0.0 && product.abs() < 0x1.0p-512 {
    // Boost before multiplying: even value*weight itself can round to 0.
    let boosted = if value.abs() < weight {
      value * 0x1.0p512 * weight
    } else {
      weight * 0x1.0p512 * value
    }
    let terms = basis_terms(self.degree, direction, fn(_) { boosted })
    return self.accumulate(terms, weight, 1, None, tiny=true)
  }
  let scale = if finite(product) { 1.0 } else { 4.0 }
  let amplitude = if scale == 1.0 { product } else { value / scale * weight }
  // Even with an ordinary sample weight, individual harmonics can be
  // below the representable range until many samples are combined.
  let tails = Array::make(self.sums.length(), 0.0)
  let factors = basis_terms(
    self.degree,
    direction,
    fn(_) { amplitude },
    tiny=Some(tails),
  )
  if scale != 1.0 {
    for i in 0..<factors.length() {
      factors[i] *= scale
      tails[i] *= scale
    }
  }
  self.accumulate(factors, weight, 1, None, tails=Some(tails))
}

///|
/// Merge both halves of a compensated sum. Stage every change before
/// committing so a failed push, merge or self-merge is atomic.
fn ProjectionAccumulator::accumulate(
  self : ProjectionAccumulator,
  terms : Array[Double],
  weight : Double,
  count : Int32,
  partial : ProjectionAccumulator?,
  tiny~ : Bool = false,
  tails~ : Array[Double]? = None,
) -> Result[Unit, HarmonicError] {
  let target = if tiny { self.tiny_sums } else { self.sums }
  let tail = if tiny { self.tiny_corrections } else { self.corrections }
  let sums = target.copy()
  let corrections = tail.copy()
  for i in 0..<terms.length() {
    corrections[i] += sum_error(sums[i], terms[i])
    sums[i] += terms[i]
    if partial is Some(other) {
      corrections[i] += other.corrections[i]
    }
    if !finite(sums[i] + corrections[i]) {
      return Err(InvalidInput("projection coefficient overflow"))
    }
  }
  let next_weight = self.weight + weight
  let low = self.weight_correction +
    sum_error(self.weight, weight) +
    (if partial is Some(other) { other.weight_correction } else { 0.0 })
  if !finite(next_weight + low) {
    return Err(InvalidInput("projection weight overflow"))
  }
  for i in 0..<terms.length() {
    target[i] = sums[i]
    tail[i] = corrections[i]
    if tails is Some(low_terms) {
      let term = low_terms[i]
      self.tiny_corrections[i] += sum_error(self.tiny_sums[i], term)
      self.tiny_sums[i] += term
    }
    if partial is Some(other) {
      // A boosted amplitude is at most one and |Y_lm| < 4 for l <= 64.
      // A separately boosted mode has magnitude <= 4 too. Even at
      // the sample limit the tiny bucket cannot overflow.
      let term = other.tiny_sums[i]
      let extra = other.tiny_corrections[i]
      self.tiny_corrections[i] += sum_error(self.tiny_sums[i], term) + extra
      self.tiny_sums[i] += term
    }
  }
  self.weight = next_weight
  self.weight_correction = low
  self.samples += count
  Ok(())
}

///|
pub fn ProjectionAccumulator::samples(self : ProjectionAccumulator) -> Int32 {
  self.samples
}

///|
pub fn ProjectionAccumulator::weight(self : ProjectionAccumulator) -> Double {
  self.weight + self.weight_correction
}

///|
/// Snapshot coefficients. No division by total weight: weights already encode solid angle.
pub fn ProjectionAccumulator::spectrum(
  self : ProjectionAccumulator,
) -> Result[Spectrum, HarmonicError] {
  if self.samples == 0 || self.weight == 0.0 {
    return Err(InvalidInput("projection has no positive measure"))
  }
  Spectrum::new(
    self.degree,
    Array::makei(self.sums.length(), fn(i) {
      let high = self.sums[i] + self.corrections[i]
      let low = self.tiny_sums[i] + self.tiny_corrections[i]
      high + low * 0x1.0p-512
    }),
  )
}

///|
/// Combine an independent partial integral. No shared mutable arrays are introduced.
/// Both accumulator states are unchanged if the combined values overflow.
pub fn ProjectionAccumulator::merge(
  self : ProjectionAccumulator,
  other : ProjectionAccumulator,
) -> Result[Unit, HarmonicError] {
  if self.degree != other.degree {
    return Err(InvalidInput("projection band limits differ"))
  }
  if other.samples > 2_147_483_647 - self.samples {
    return Err(InvalidInput("projection sample counter overflow"))
  }
  self.accumulate(other.sums, other.weight, other.samples, Some(other))
}

///|
/// Integrate a sampled field against another sampled field on a sphere grid.
pub fn SphereGrid::inner_product(
  self : SphereGrid,
  a : Array[Double],
  b : Array[Double],
) -> Result[Double, HarmonicError] {
  if a.length() != self.size() {
    return Err(ShapeMismatch(self.size(), a.length()))
  }
  if b.length() != self.size() {
    return Err(ShapeMismatch(self.size(), b.length()))
  }
  // One exponent cannot cover every product of two finite Doubles. Accumulate
  // three ranges separately, scaling the factors *before* rounding a product.
  // Even the largest boosted or reduced terms leave room for the 4*pi measure.
  let mut sum = 0.0
  let mut tail = 0.0
  let mut tiny = 0.0
  let mut tiny_tail = 0.0
  let mut large = 0.0
  let mut large_tail = 0.0
  for ring in 0..<self.rings() {
    let weight = self.quadrature.weights[ring] *
      2.0 *
      @math.PI /
      self.nphi.to_double()
    for j in 0..<self.nphi {
      let i = ring * self.nphi + j
      let x = a[i]
      let y = b[i]
      if !finite(x) || !finite(y) {
        return Err(InvalidInput("non-finite inner product sample"))
      }
      if x == 0.0 || y == 0.0 {
        continue
      }
      let product = x * y
      if product.abs() < 1.0e-280 {
        let boosted = if x.abs() < y.abs() {
          x * 0x1.0p128 * y
        } else {
          y * 0x1.0p128 * x
        }
        let term = boosted * weight
        tiny_tail += sum_error(tiny, term)
        tiny += term
      } else if product.abs() > 1.0e240 {
        let term = x * 0x1.0p-520 * (y * 0x1.0p-520) * weight
        large_tail += sum_error(large, term)
        large += term
      } else {
        let term = product * weight
        tail += sum_error(sum, term)
        sum += term
      }
    }
  }
  let result = (large + large_tail) * 0x1.0p520 * 0x1.0p520 +
    (sum + tail) +
    (tiny + tiny_tail) * 0x1.0p-128
  if finite(result) {
    Ok(result)
  } else {
    Err(InvalidInput("inner product overflow"))
  }
}
