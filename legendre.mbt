///|
/// Fully normalized associated Legendre functions q_lm for nonnegative order.
/// Entries with negative order are zero; the layout is shared with real coefficients.
/// The Condon-Shortley phase is included. No factorials are formed.
pub fn normalized_legendre(
  degree : Int32,
  x : Double,
) -> Result[Array[Double], HarmonicError] {
  if !valid_degree(degree) {
    return Err(InvalidDegree(degree))
  }
  if !finite(x) || x < -1.0 || x > 1.0 {
    return Err(InvalidInput("Legendre argument outside [-1,1]"))
  }
  let (odd, even, equator) = equator_factors(x)
  let (s, pole) = polar_factors(@cmp.maximum(0.0, (1.0 - x) * (1.0 + x)).sqrt())
  // q_mm can underflow before the recurrence reaches a representable q_lm.
  // Keep both shared powers outside the recurrence until the final rounding.
  let values = legendre_factors(degree, odd, even, s)
  if pole != 0 || equator != 0 {
    for l in 1..<=degree {
      for m in 0..<=l {
        let shift = m * pole + (l - m) % 2 * equator
        if shift != 0 {
          let i = index_of(l, m)
          values[i] = @math.scalbn(values[i], shift)
        }
      }
    }
  }
  Ok(values)
}

///|
/// q_lm is odd in x when l-m is odd. Defer one exponent on those rows:
/// the even -> odd transition divides x by 2^shift; the reverse restores it.
/// The theta derivative has opposite parity and uses the same two factors.
fn equator_factors(x : Double, extra~ : Int32 = 0) -> (Double, Double, Int32) {
  if extra != 0 {
    // x is the mantissa of a Cartesian ratio below 1e-280. The reverse
    // transition contains its square, negligible next to the even term.
    return (x, 0.0, extra)
  }
  let (odd, shift) = polar_factors(x)
  let even = if shift == 0 { x } else { @math.scalbn(x, shift) }
  (odd, even, shift)
}

///|
/// Supplied sine preserves relative precision in angular derivatives near poles.
fn legendre_factors(
  degree : Int32,
  odd : Double,
  even : Double,
  s : Double,
  divide_sin~ : Bool = false,
) -> Array[Double] {
  let values = Array::make((degree + 1) * (degree + 1), 0.0)
  values[0] = 1.0 / (4.0 * @math.PI).sqrt()
  for m = 0; m <= degree; m = m + 1 {
    if m > 0 {
      let md = m.to_double()
      // Omitting the first sine gives q_lm / sin(theta) for every m > 0.
      // Do this before forming powers of sine, not after they underflow.
      let factor = if divide_sin && m == 1 { 1.0 } else { s }
      values[index_of(m, m)] = -((2.0 * md + 1.0) / (2.0 * md)).sqrt() *
        factor *
        values[index_of(m - 1, m - 1)]
    }
    if m < degree {
      values[index_of(m + 1, m)] = (2.0 * m.to_double() + 3.0).sqrt() *
        odd *
        values[index_of(m, m)]
    }
    for l = m + 2; l <= degree; l = l + 1 {
      let ld = l.to_double()
      let md = m.to_double()
      let denom = ld * ld - md * md
      let a = ((4.0 * ld * ld - 1.0) / denom).sqrt()
      let b = ((2.0 * ld + 1.0) *
      ((ld - 1.0) * (ld - 1.0) - md * md) /
      ((2.0 * ld - 3.0) * denom)).sqrt()
      let x = if (l - m) % 2 == 1 { odd } else { even }
      values[index_of(l, m)] = a * x * values[index_of(l - 1, m)] -
        b * values[index_of(l - 2, m)]
    }
  }
  values
}
