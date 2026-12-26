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
/// Form one weighted term per signed mode without first rounding a tiny
/// basis to zero. Used for field evaluation, directional encoding and projection.
fn basis_terms(
  degree : Int32,
  direction : Direction,
  amplitude : (Int32) -> Double,
) -> Array[Double] {
  let (s, deferred) = polar_factors(direction.st)
  let (odd, even, equator) = equator_factors(direction.ct)
  let q = legendre_factors(degree, odd, even, s)
  for l in 0..<=degree {
    let i = index_of(l, 0)
    q[i] = polar_product(amplitude(i), q[i], l % 2 * equator)
  }
  let root_two = 2.0.sqrt()
  let mut c = 1.0
  let mut sphi = 0.0
  for m = 1; m <= degree; m = m + 1 {
    let (next_c, next_s) = direction.next_phase(m, c, sphi)
    c = next_c
    sphi = next_s
    let (cosine, c_shift) = polar_factors(c)
    let (sine, s_shift) = polar_factors(sphi)
    for l = m; l <= degree; l = l + 1 {
      let pos = index_of(l, m)
      let neg = index_of(l, -m)
      let shift = deferred * m + (l - m) % 2 * equator
      let value = q[pos] * root_two
      q[pos] = polar_product(amplitude(pos), value * cosine, shift + c_shift)
      q[neg] = polar_product(amplitude(neg), value * sine, shift + s_shift)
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
