///|
/// A point on the unit sphere: colatitude theta in [0,pi], longitude phi in [0,2pi).
struct Direction {
  theta : Double
  phi : Double
  // Do not reconstruct these from rounded atan2 results near an axis.
  st : Double
  ct : Double
  cp : Double
  sp : Double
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
  Ok({
    theta,
    phi: reduced,
    st: if theta == @math.PI {
      0.0
    } else {
      @math.sin(theta)
    },
    ct: if theta == @math.PI / 2.0 {
      0.0
    } else {
      @math.cos(theta)
    },
    cp: if reduced.abs() == @math.PI / 2.0 || reduced.abs() == 1.5 * @math.PI {
      0.0
    } else {
      @math.cos(reduced)
    },
    sp: if reduced.abs() == @math.PI {
      0.0
    } else {
      @math.sin(reduced)
    },
  })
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
  (self.st * self.cp, self.st * self.sp, self.ct)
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
  let c = z / scale
  // Normalize azimuth separately, even when z dominates the vector.
  let transverse_scale = @cmp.maximum(x.abs(), y.abs())
  let (transverse, cp, sp) = if transverse_scale == 0.0 {
    (0.0, 1.0, 0.0)
  } else {
    let a = x / transverse_scale
    let b = y / transverse_scale
    let length = (a * a + b * b).sqrt()
    (transverse_scale / scale * length, a / length, b / length)
  }
  let norm = (transverse * transverse + c * c).sqrt()
  Ok({
    theta: @math.atan2(transverse, c),
    phi: @math.atan2(sp, cp),
    st: transverse / norm,
    ct: c / norm,
    cp,
    sp,
  })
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
/// Advance exp(i*m*phi) without rounding a small Cartesian offset away.
fn Direction::next_phase(
  self : Direction,
  c : Double,
  s : Double,
) -> (Double, Double) {
  (self.cp * c - self.sp * s, self.sp * c + self.cp * s)
}
