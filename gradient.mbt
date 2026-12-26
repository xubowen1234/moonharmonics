///|
/// Cartesian tangent gradient on the unit sphere; unlike coordinate derivatives it is defined at poles.
struct TangentGradient {
  x : Double
  y : Double
  z : Double
}

///|
pub fn TangentGradient::components(
  self : TangentGradient,
) -> (Double, Double, Double) {
  (self.x, self.y, self.z)
}

///|
pub fn TangentGradient::norm(self : TangentGradient) -> Double {
  let scale = @cmp.maximum(
    self.x.abs(),
    @cmp.maximum(self.y.abs(), self.z.abs()),
  )
  if scale == 0.0 {
    return 0.0
  }
  let x = self.x / scale
  let y = self.y / scale
  let z = self.z / scale
  scale * (x * x + y * y + z * z).sqrt()
}

///|
/// Evaluate the gradient using differentiated recurrences, including exact polar limits.
/// Recurrences differentiate with respect to theta directly, avoiding division by sin(theta).
pub fn Spectrum::gradient(
  self : Spectrum,
  direction : Direction,
) -> Result[TangentGradient, HarmonicError] {
  // The constant term has zero derivative, irrespective of its magnitude.
  let scale = self.synthesis_scale(1)
  linear_parts(
    self.coefficients,
    scale,
    fn(a, k) { self.gradient_part(direction, a, k) },
    fn(a, b) { { x: a.x + b.x, y: a.y + b.y, z: a.z + b.z, } },
  )
}

///|
fn Spectrum::gradient_part(
  self : Spectrum,
  direction : Direction,
  coeffs : Array[Double],
  scale : Double,
) -> Result[TangentGradient, HarmonicError] {
  let x = direction.ct
  let s = direction.st
  if s == 0.0 {
    let mut gx = 0.0
    let mut gy = 0.0
    let mut cx = 0.0
    let mut cy = 0.0
    for l = 1; l <= self.degree; l = l + 1 {
      let mut factor = -((2 * l + 1).to_double() *
      (l * (l + 1)).to_double() /
      (8.0 * @math.PI)).sqrt()
      if x < 0.0 && l % 2 == 0 {
        factor = -factor
      }
      let dx = coeffs[index_of(l, 1)] * scale * factor
      let dy = coeffs[index_of(l, -1)] * scale * factor
      cx += sum_error(gx, dx)
      cy += sum_error(gy, dy)
      gx += dx
      gy += dy
    }
    gx = (gx + cx) / scale
    gy = (gy + cy) / scale
    if !finite(gx) || !finite(gy) {
      return Err(InvalidInput("polar gradient overflow"))
    }
    return Ok({ x: gx, y: gy, z: 0.0, })
  }
  // For m>0, differentiate after factoring out sin(theta)^(m-1) near
  // poles. The diagonal derivative is m*cos(theta)*q_mm/sin(theta).
  // The zonal derivative has a separate common factor of sin(theta).
  let (base, deferred) = polar_factors(s)
  let (odd, even, equator) = equator_factors(x)
  let q = legendre_factors(self.degree, odd, even, base, divide_sin=true)
  let derivative = Array::make(self.size(), 0.0)
  for m = 0; m <= self.degree; m = m + 1 {
    let sine = if m == 0 { 1.0 } else { s * s }
    if m > 0 {
      derivative[index_of(m, m)] = m.to_double() * odd * q[index_of(m, m)]
    }
    if m < self.degree {
      let factor = (2.0 * m.to_double() + 3.0).sqrt()
      derivative[index_of(m + 1, m)] = factor *
        (-sine * q[index_of(m, m)] + even * derivative[index_of(m, m)])
    }
    for l = m + 2; l <= self.degree; l = l + 1 {
      let ld = l.to_double()
      let md = m.to_double()
      let a = ((4.0 * ld * ld - 1.0) / (ld * ld - md * md)).sqrt()
      let b = ((2.0 * ld + 1.0) *
      ((ld - 1.0) * (ld - 1.0) - md * md) /
      ((2.0 * ld - 3.0) * (ld * ld - md * md))).sqrt()
      let transition = if (l - m) % 2 == 0 { odd } else { even }
      derivative[index_of(l, m)] = a *
        (
          -sine * q[index_of(l - 1, m)] +
          transition * derivative[index_of(l - 1, m)]
        ) -
        b * derivative[index_of(l - 2, m)]
    }
  }
  let mut dt = 0.0
  let mut dp = 0.0
  let mut ct = 0.0
  let mut cp = 0.0
  for l in 1..<=self.degree {
    let zonal = polar_product(
      coeffs[index_of(l, 0)] * scale * s,
      derivative[index_of(l, 0)],
      (l + 1) % 2 * equator,
    )
    ct += sum_error(dt, zonal)
    dt += zonal
    let mut c = 1.0
    let mut sn = 0.0
    for m = 1; m <= l; m = m + 1 {
      let (next_c, next_s) = direction.next_phase(m, c, sn)
      c = next_c
      sn = next_s
      let pos = coeffs[index_of(l, m)] * scale
      let neg = coeffs[index_of(l, -m)] * scale
      let shift = deferred * (m - 1)
      let polar = 2.0.sqrt() * derivative[index_of(l, m)]
      let azimuth = 2.0.sqrt() * q[index_of(l, m)] * m.to_double()
      let (cosine, c_shift) = polar_factors(c)
      let (sine, s_shift) = polar_factors(sn)
      let dt_shift = shift + (l - m + 1) % 2 * equator
      let dp_shift = shift + (l - m) % 2 * equator
      let t1 = polar_product(pos, polar * cosine, dt_shift + c_shift)
      let t2 = polar_product(neg, polar * sine, dt_shift + s_shift)
      let p1 = polar_product(pos, -azimuth * sine, dp_shift + s_shift)
      let p2 = polar_product(neg, azimuth * cosine, dp_shift + c_shift)
      ct += sum_error(dt, t1)
      dt += t1
      ct += sum_error(dt, t2)
      dt += t2
      cp += sum_error(dp, p1)
      dp += p1
      cp += sum_error(dp, p2)
      dp += p2
    }
  }
  let cphi = direction.cp
  let sphi = direction.sp
  let gx = (x * dt * cphi - sphi * dp + (x * ct * cphi - sphi * cp)) / scale
  let gy = (x * dt * sphi + cphi * dp + (x * ct * sphi + cphi * cp)) / scale
  let gz = -s * (dt + ct) / scale
  if !finite(gx) || !finite(gy) || !finite(gz) {
    Err(InvalidInput("gradient overflow"))
  } else {
    Ok({ x: gx, y: gy, z: gz, })
  }
}
