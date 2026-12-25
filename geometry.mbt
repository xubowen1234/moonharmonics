///|
/// A point on the unit sphere: colatitude theta in [0,pi], longitude phi in [0,2pi).
struct Direction {
  theta : Double
  phi : Double
}

///|
fn finite(x : Double) -> Bool {
  x == x && x - x == 0.0
}

///|
/// Validate angles in radians. Longitudes up to 1.0e12 radians are reduced modulo 2pi.
pub fn Direction::new(
  theta : Double,
  phi : Double,
) -> Result[Direction, HarmonicError] {
  if !finite(theta) || theta < 0.0 || theta > @math.PI {
    return Err(InvalidInput("colatitude must be finite and in [0,pi]"))
  }
  if !finite(phi) || phi.abs() > 1.0e12 {
    return Err(InvalidInput("longitude must be finite and bounded by 1.0e12"))
  }
  let period = 2.0 * @math.PI
  // Keep a small negative longitude signed for trigonometry. Adding 2*pi
  // here can round an entire nonzero direction offset out of existence.
  let reduced = if phi.abs() < period { phi } else { signed_angle(phi) }
  Ok({ theta, phi: reduced, })
}

///|
pub fn Direction::theta(self : Direction) -> Double {
  self.theta
}

///|
pub fn Direction::phi(self : Direction) -> Double {
  let period = 2.0 * @math.PI
  let wrapped = if self.phi < 0.0 { self.phi + period } else { self.phi }
  if wrapped >= period {
    0.0
  } else {
    wrapped
  }
}

///|
/// Return the Cartesian unit vector, with theta measured from the positive z axis.
pub fn Direction::cartesian(self : Direction) -> (Double, Double, Double) {
  let s = self.polar_sine()
  (s * @math.cos(self.phi), s * @math.sin(self.phi), @math.cos(self.theta))
}

///|
/// Normalize a nonzero Cartesian vector. Scale first to avoid squared-length overflow.
pub fn Direction::from_cartesian(
  x : Double,
  y : Double,
  z : Double,
) -> Result[Direction, HarmonicError] {
  if !finite(x) || !finite(y) || !finite(z) {
    return Err(InvalidInput("Cartesian coordinates must be finite"))
  }
  let scale = @cmp.maximum(x.abs(), @cmp.maximum(y.abs(), z.abs()))
  if scale == 0.0 {
    return Err(InvalidInput("zero vector has no direction"))
  }
  let a = x / scale
  let b = y / scale
  let c = z / scale
  // acos(z / norm) rounds tiny but representable polar inclinations to zero.
  // Scale the transverse norm separately so even its square cannot underflow.
  let transverse_scale = @cmp.maximum(a.abs(), b.abs())
  let transverse = if transverse_scale == 0.0 {
    0.0
  } else {
    let ax = a / transverse_scale
    let by = b / transverse_scale
    transverse_scale * (ax * ax + by * by).sqrt()
  }
  Direction::new(@math.atan2(transverse, c), @math.atan2(b, a))
}

///|
/// Numerically stable great-circle distance in radians, including antipodes.
pub fn Direction::distance(self : Direction, other : Direction) -> Double {
  let (a, b, c) = self.cartesian()
  let (x, y, z) = other.cartesian()
  let cross_x = b * z - c * y
  let cross_y = c * x - a * z
  let cross_z = a * y - b * x
  let sine = @math.hypot(@math.hypot(cross_x, cross_y), cross_z)
  @math.atan2(sine, a * x + b * y + c * z)
}

///|
/// Retain signed small angles, and let the trig functions reduce large
/// arguments without subtracting a rounded multiple of 2*pi ourselves.
fn signed_angle(angle : Double) -> Double {
  if angle.abs() <= @math.PI {
    angle
  } else if angle.abs() == 2.0 * @math.PI {
    0.0
  } else {
    @math.atan2(@math.sin(angle), @math.cos(angle))
  }
}

///|
/// In the angle API pi denotes the exact south pole, not a tiny latitude circle.
fn Direction::polar_sine(self : Direction) -> Double {
  if self.theta == @math.PI {
    0.0
  } else {
    @math.sin(self.theta)
  }
}
