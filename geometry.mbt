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
  // A nonzero denominator records the exact longitude of a tensor sample.
  grid_index : Int32
  grid_count : Int32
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
  let (grid_index, grid_count) = binary_longitude(reduced)
  let (cp, sp) = if grid_count == 0 {
    (@math.cos(reduced), @math.sin(reduced))
  } else {
    grid_phase(grid_index, grid_count)
  }
  Ok({
    theta,
    phi: reduced,
    grid_index,
    grid_count,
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
    cp,
    sp,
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
    grid_index: 0,
    grid_count: 0,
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
  } else {
    if angle.abs() <= 2.0 * @math.PI {
      let (k, n) = binary_longitude(angle)
      if n != 0 {
        let signed = if k > n / 2 { k - n } else { k }
        return signed.to_double() * (@math.PI / 128.0)
      }
    }
    @math.atan2(@math.sin(angle), @math.cos(angle))
  }
}

///|
/// Advance exp(i*m*phi) without rounding a small Cartesian offset away.
fn Direction::next_phase(
  self : Direction,
  order : Int32,
  c : Double,
  s : Double,
) -> (Double, Double) {
  if self.grid_count != 0 {
    return grid_phase(order * self.grid_index, self.grid_count)
  }
  (self.cp * c - self.sp * s, self.sp * c + self.cp * s)
}

///|
/// Exact signed permutation, including negative turns. No angle tolerance.
fn quarter_turn(k : Int32, c : Double, s : Double) -> (Double, Double) {
  match (k % 4 + 4) % 4 {
    0 => (c, s)
    1 => (-s, c)
    2 => (-c, -s)
    _ => (s, -c)
  }
}

///|
/// Reduce the rational phase to the nearest quadrant *before* using floats.
/// Opposite meridians therefore use identical magnitudes and opposite signs.
fn grid_phase(index : Int32, count : Int32) -> (Double, Double) {
  let k = (4 * index + count / 2) / count
  let offset = 4 * index - k * count
  if offset == 0 {
    return quarter_turn(k, 1.0, 0.0)
  }
  let a = @math.PI / 2.0 * offset.to_double() / count.to_double()
  let c = @math.cos(a)
  let s = if -2 * offset == count { -c } else { @math.sin(a) }
  quarter_turn(k, c, s)
}

///|
fn grid_direction(
  theta : Double,
  x : Double,
  index : Int32,
  count : Int32,
) -> Direction {
  let (cp, sp) = grid_phase(index, count)
  let phi = if 4 * index % count == 0 {
    (4 * index / count).to_double() * (@math.PI / 2.0)
  } else {
    2.0 * @math.PI * index.to_double() / count.to_double()
  }
  {
    theta,
    phi,
    ct: x,
    st: ((1.0 - x) * (1.0 + x)).sqrt(),
    cp,
    sp,
    grid_index: index,
    grid_count: count,
  }
}

///|
/// For |angle| <= 2*pi, recover exact binary subdivisions of a turn.
/// 256 = 4 * maximum order. Never round a nearby angle onto a node.
fn binary_longitude(angle : Double) -> (Int32, Int32) {
  let unit = @math.PI / 128.0
  let k = (angle.abs() / unit + 0.5).to_int()
  if angle.abs() != k.to_double() * unit {
    return (0, 0)
  }
  (if angle < 0.0 { 256 - k } else { k }, 256)
}
