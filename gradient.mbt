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
  let s = @math.scalbn(direction.st, direction.st_exp)
  if direction.st == 0.0 {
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
  let (base, pole) = polar_factors(direction.st)
  let deferred = pole + direction.st_exp
  let (odd, even, equator) = equator_factors(x, extra=direction.ct_exp)
  let q = legendre_factors(self.degree, odd, even, base, divide_sin=true)
  // Near either pole, horizontal terms from the two angle derivatives
  // can cancel to O(s^2). For m>0 write the mode as F(x)*(X+iY)^m,
  // x=cos(theta). Instead of d/dtheta, propagate H=m*F+x*F' with the
  // same factored sine power as q. Its projection is a radial correction
  // to the Cartesian derivative of (X+iY)^m at phase (m-1)*phi.
  let cartesian = s.abs() < 0.125
  let derivative = Array::make(self.size(), 0.0)
  for m = 0; m <= self.degree; m = m + 1 {
    let direct = cartesian && m > 0
    // H_l = a*x*(H_{l-1}+F_{l-1}) - b*H_{l-2}.
    let source = if direct { x } else if m == 0 { -1.0 } else { -s * s }
    if m > 0 {
      derivative[index_of(m, m)] = m.to_double() *
        (if direct { 1.0 } else { odd }) *
        q[index_of(m, m)]
    }
    if m < self.degree {
      let factor = (2.0 * m.to_double() + 3.0).sqrt()
      derivative[index_of(m + 1, m)] = factor *
        (source * q[index_of(m, m)] + even * derivative[index_of(m, m)])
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
          source * q[index_of(l - 1, m)] +
          transition * derivative[index_of(l - 1, m)]
        ) -
        b * derivative[index_of(l - 2, m)]
    }
  }
  let dt = PolarSum::new()
  let dp = PolarSum::new()
  let x_sum = PolarSum::new()
  let y_sum = PolarSum::new()
  for l in 1..<=self.degree {
    dt.product(
      coeffs[index_of(l, 0)] * scale * base,
      derivative[index_of(l, 0)],
      (l + 1) % 2 * equator + deferred,
    )
    if cartesian {
      // In this branch dp stores the cylindrical radial correction.
      dp.product(
        coeffs[index_of(l, 0)] * scale * base,
        x * derivative[index_of(l, 0)],
        deferred,
      )
    }
    let mut prev_x = 0
    let mut prev_y = 0
    let mut c = 1.0
    let mut sn = 0.0
    for m = 1; m <= l; m = m + 1 {
      let (next_c, next_s, cx, sy) = direction.next_phase(m, c, sn)
      let pos = coeffs[index_of(l, m)] * scale
      let neg = coeffs[index_of(l, -m)] * scale
      let shift = deferred * (m - 1)
      let h = 2.0.sqrt() * derivative[index_of(l, m)]
      let azimuth = 2.0.sqrt() * q[index_of(l, m)] * m.to_double()
      if cartesian {
        let (u, eu) = polar_factors(c)
        let (v, ev) = polar_factors(sn)
        x_sum.product(pos, azimuth * u, shift + eu + prev_x)
        x_sum.product(neg, azimuth * v, shift + ev + prev_y)
        y_sum.product(pos, -azimuth * v, shift + ev + prev_y)
        y_sum.product(neg, azimuth * u, shift + eu + prev_x)
      }
      c = next_c
      sn = next_s
      prev_x = cx
      prev_y = sy
      let (cosine, c_shift) = polar_factors(c)
      let (sine, s_shift) = polar_factors(sn)
      let dt_shift = shift + (l - m + 1) % 2 * equator
      let dp_shift = shift + (l - m) % 2 * equator
      let polar = if cartesian { (azimuth - s * s * h) / x } else { h }
      dt.product(pos, polar * cosine, dt_shift + c_shift + cx)
      dt.product(neg, polar * sine, dt_shift + s_shift + sy)
      if cartesian {
        let radial = -base * base * h
        dp.product(pos, radial * cosine, shift + 2 * deferred + c_shift + cx)
        dp.product(neg, radial * sine, shift + 2 * deferred + s_shift + sy)
      } else {
        dp.product(pos, -azimuth * sine, dp_shift + s_shift + sy)
        dp.product(neg, azimuth * cosine, dp_shift + c_shift + cx)
      }
    }
  }
  // Factor the azimuth too: even a normal axial cosine times a
  // subnormal sin(phi) can round to zero before a large derivative
  // is applied. Cartesian inputs may already carry a deferred exponent.
  let (axial, exponent) = polar_factors(x)
  let shift = direction.ct_exp + exponent
  let (cp, cp_shift) = polar_factors(direction.cp)
  let (sp, sp_shift) = polar_factors(direction.sp)
  let cx = direction.cp_exp + cp_shift
  let sy = direction.sp_exp + sp_shift
  let z_sum = PolarSum::new()
  if cartesian {
    x_sum.project(dp, cp, cx)
    y_sum.project(dp, sp, sy)
  } else {
    x_sum.project(dt, axial * cp, shift + cx)
    x_sum.project(dp, -sp, sy)
    y_sum.project(dt, axial * sp, shift + sy)
    y_sum.project(dp, cp, cx)
  }
  z_sum.project(dt, -base, deferred)
  let gx = x_sum.result(scale)
  let gy = y_sum.result(scale)
  let gz = z_sum.result(scale)
  if !finite(gx) || !finite(gy) || !finite(gz) {
    Err(InvalidInput("gradient overflow"))
  } else {
    Ok({ x: gx, y: gy, z: gz, })
  }
}

///|
/// Project both compensated lanes before undoing any amplitude scaling.
fn PolarSum::project(
  self : PolarSum,
  src : PolarSum,
  factor : Double,
  exponent : Int32,
) -> Unit {
  self.product(src.high, factor, exponent)
  self.product(src.error, factor, exponent)
  self.product(src.low, factor, exponent - 512)
  self.product(src.tail, factor, exponent - 512)
}
