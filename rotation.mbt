///|
/// Active rotation about +z: rotated(theta,phi)=original(theta,phi-angle).
/// This is an exact two-by-two rotation in each signed-order pair, not general SO(3).
pub fn Spectrum::rotate_z(
  self : Spectrum,
  angle : Double,
) -> Result[Spectrum, HarmonicError] {
  let reduced = match rotation_angle(angle) {
    Ok(a) => a
    Err(e) => return Err(e)
  }
  let values = self.values()
  for m = 1; m <= self.degree; m = m + 1 {
    let (c, s) = rotation_phase(reduced, m)
    for l = m; l <= self.degree; l = l + 1 {
      let positive = self.coefficients[index_of(l, m)]
      let negative = self.coefficients[index_of(l, -m)]
      let (x, y) = rotate_pair(c, s, positive, negative)
      values[index_of(l, m)] = x
      values[index_of(l, -m)] = y
    }
  }
  Spectrum::new(self.degree, values)
}

///|
/// Encode a weighted point direction: coefficients are amplitude*R_lm(direction).
/// This is a truncated delta distribution, not a continuous unit-energy point source.
pub fn encode_direction(
  degree : Int32,
  direction : Direction,
  amplitude : Double,
) -> Result[Spectrum, HarmonicError] {
  if !finite(amplitude) {
    return Err(InvalidInput("encoding amplitude must be finite"))
  }
  if !valid_degree(degree) {
    return Err(InvalidDegree(degree))
  }
  let values = basis_terms(degree, direction, fn(_) { amplitude })
  Spectrum::new(degree, values)
}

///|
/// Only exact cardinal angles take the permutation path. In particular,
/// keep the sign and magnitude of offsets adjacent to a quarter turn.
fn rotation_phase(angle : Double, order : Int32) -> (Double, Double) {
  let (k, n) = binary_longitude(angle)
  if n != 0 {
    grid_phase(k * order, n)
  } else {
    let a = angle * order.to_double()
    (@math.cos(a), @math.sin(a))
  }
}

///|
fn rotate_pair(
  c : Double,
  s : Double,
  x : Double,
  y : Double,
) -> (Double, Double) {
  if @cmp.maximum(x.abs(), y.abs()) < 1.0e-280 {
    let a = x * 0x1.0p128
    let b = y * 0x1.0p128
    ((c * a - s * b) * 0x1.0p-128, (s * a + c * b) * 0x1.0p-128)
  } else {
    (c * x - s * y, s * x + c * y)
  }
}
