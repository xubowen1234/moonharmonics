///|
/// Evaluate the real orthonormal basis at one direction.
/// Positive orders are cosine terms, negative orders sine terms, both with CS phase.
pub fn real_basis(
  degree : Int32,
  direction : Direction,
) -> Result[Array[Double], HarmonicError] {
  if !valid_degree(degree) {
    return Err(InvalidDegree(degree))
  }
  Ok(basis_terms(degree, direction, fn(_) { 1.0 }))
}

///|
/// Split a signed angular factor into a mantissa and a binary exponent. For L <= 64,
/// (1e-4)^L is still normal, so ordinary directions need no rescaling.
/// Near a pole each recurrence for order m shares the exponent m*shift.
fn polar_factors(s : Double) -> (Double, Int32) {
  if s == 0.0 || s.abs() >= 1.0e-4 {
    return (s, 0)
  }
  let shift = @math.log2(s.abs()).floor().to_int() + 1
  (@math.scalbn(s, -shift), shift)
}

///|
/// Restore the shared exponent only after including the normalized factor
/// and the coefficient. Reserve headroom if their product itself overflows.
fn polar_product(amplitude : Double, factor : Double, shift : Int32) -> Double {
  let term = amplitude * factor
  if shift == 0 {
    term
  } else if finite(term) {
    @math.scalbn(term, shift)
  } else {
    @math.scalbn(amplitude * 0x1.0p-128 * factor, shift + 128)
  }
}

///|
/// Keep a small weighted term in units of 2^-512. The angular factors
/// can make it tiny even when the amplitude is large. Recompute from
/// the operands, not from the possibly rounded (or zero) product.
fn split_product(a : Double, b : Double, shift : Int32) -> (Double, Double) {
  let term = polar_product(a, b, shift)
  if term.abs() >= 0x1.0p-512 || a == 0.0 || b == 0.0 {
    return (term, 0.0)
  }
  // A deferred exponent can absorb the boost. Otherwise |a*b| < 1,
  // so the smaller factor can be scaled up before multiplication.
  let low = if shift <= -512 {
    polar_product(a, b, shift + 512)
  } else if a.abs() < b.abs() {
    polar_product(a * 0x1.0p512, b, shift)
  } else {
    polar_product(a, b * 0x1.0p512, shift)
  }
  (0.0, low)
}

///|
/// Apply compensation separately to each scale, including tiny products
/// that would round to zero before summation or before undoing headroom.
priv struct PolarSum {
  mut high : Double
  mut error : Double
  mut low : Double
  mut tail : Double
}

///|
fn PolarSum::new() -> PolarSum {
  { high: 0.0, error: 0.0, low: 0.0, tail: 0.0, }
}

///|
fn PolarSum::add(self : PolarSum, hi : Double, lo : Double) -> Unit {
  if hi != 0.0 {
    self.error += sum_error(self.high, hi)
    self.high += hi
  }
  if lo != 0.0 {
    self.tail += sum_error(self.low, lo)
    self.low += lo
  }
}

///|
fn PolarSum::product(
  self : PolarSum,
  a : Double,
  b : Double,
  shift : Int32,
) -> Unit {
  if a == 0.0 || b == 0.0 {
    return
  }
  let (hi, lo) = split_product(a, b, shift)
  self.add(hi, lo)
}

///|
fn PolarSum::result(self : PolarSum, scale : Double) -> Double {
  (self.high + self.error) / scale +
  (self.low + self.tail) * (0x1.0p-512 / scale)
}

///|
/// Form one weighted term per signed mode without first rounding a tiny
/// basis to zero. Used for field evaluation, directional encoding and projection.
fn basis_terms(
  degree : Int32,
  direction : Direction,
  amplitude : (Int32) -> Double,
  tiny~ : Array[Double]? = None,
) -> Array[Double] {
  let weighted = fn(i : Int32, factor : Double, shift : Int32) {
    match tiny {
      None => polar_product(amplitude(i), factor, shift)
      Some(low) => {
        let (hi, lo) = split_product(amplitude(i), factor, shift)
        low[i] = lo
        hi
      }
    }
  }
  let (s, deferred) = polar_factors(direction.st)
  let (odd, even, equator) = equator_factors(
    direction.ct,
    extra=direction.ct_exp,
  )
  let q = legendre_factors(degree, odd, even, s)
  for l in 0..<=degree {
    let i = index_of(l, 0)
    q[i] = weighted(i, q[i], l % 2 * equator)
  }
  let root_two = 2.0.sqrt()
  let mut c = 1.0
  let mut sphi = 0.0
  for m = 1; m <= degree; m = m + 1 {
    let (next_c, next_s, cx, sy) = direction.next_phase(m, c, sphi)
    c = next_c
    sphi = next_s
    let (cosine, c_shift) = polar_factors(c)
    let (sine, s_shift) = polar_factors(sphi)
    for l = m; l <= degree; l = l + 1 {
      let pos = index_of(l, m)
      let neg = index_of(l, -m)
      let shift = (deferred + direction.st_exp) * m + (l - m) % 2 * equator
      let value = q[pos] * root_two
      q[pos] = weighted(pos, value * cosine, shift + c_shift + cx)
      q[neg] = weighted(neg, value * sine, shift + s_shift + sy)
    }
  }
  q
}

///|
/// Evaluate one real harmonic. Uses the same signed-order normalization as real_basis.
pub fn real_harmonic(
  degree : Int32,
  order : Int32,
  direction : Direction,
) -> Result[Double, HarmonicError] {
  let i = match coefficient_index(degree, order) {
    Ok(i) => i
    Err(e) => return Err(e)
  }
  match real_basis(degree, direction) {
    Ok(v) => Ok(v[i])
    Err(e) => Err(e)
  }
}

///|
/// Addition-theorem check value: sum over one band's squared basis values.
pub fn basis_band_norm(
  degree : Int32,
  direction : Direction,
) -> Result[Double, HarmonicError] {
  let b = match real_basis(degree, direction) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let mut sum = 0.0
  for m = -degree; m <= degree; m = m + 1 {
    let v = b[index_of(degree, m)]
    sum = sum + v * v
  }
  Ok(sum)
}
