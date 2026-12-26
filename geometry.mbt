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
  // Only extreme Cartesian ratios need a deferred binary exponent.
  // st, ct, cp and sp then hold the corresponding significands.
  st_exp : Int32
  ct_exp : Int32
  cp_exp : Int32
  sp_exp : Int32
  // A nonzero denominator records the exact longitude of a tensor sample.
  grid_index : Int32
  grid_count : Int32
  // Exact colatitude in turns (zero denominator means unknown). Never
  // infer it from a rounded atan2, including after a Cartesian rotation.
  ring : (Int32, Int32)
  side : SidePhase?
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
    st_exp: 0,
    ct_exp: 0,
    cp_exp: 0,
    sp_exp: 0,
    grid_index,
    grid_count,
    ring: binary_longitude(theta),
    side: None,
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
  (
    polar_product(self.st, self.cp, self.st_exp + self.cp_exp),
    polar_product(self.st, self.sp, self.st_exp + self.sp_exp),
    @math.scalbn(self.ct, self.ct_exp),
  )
}

///|
/// Return a/b with full precision even if the quotient would be subnormal
/// or zero. b is positive and |a| <= b. Scale operands separately so that
/// even an input spanning the entire binary64 range has a normal mantissa.
fn cartesian_ratio(a : Double, b : Double) -> (Double, Int32) {
  let r = a / b
  if a == 0.0 || r.abs() >= 1.0e-280 {
    return (r, 0)
  }
  let ea = @math.log2(a.abs()).floor().to_int()
  let eb = @math.log2(b).floor().to_int()
  (@math.scalbn(a, -ea) / @math.scalbn(b, -eb), ea - eb)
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
  let (c, ct_exp) = cartesian_ratio(z, scale)
  let transverse_scale = @cmp.maximum(x.abs(), y.abs())
  let (radius, st_exp) = cartesian_ratio(transverse_scale, scale)
  // Normalize azimuth separately; never round radius * length before
  // applying an azimuth or a spectrum coefficient.
  let (length, cp, sp, cp_exp, sp_exp) = if transverse_scale == 0.0 {
    (1.0, 1.0, 0.0, 0, 0)
  } else {
    let (a, ax) = cartesian_ratio(x, transverse_scale)
    let (b, by) = cartesian_ratio(y, transverse_scale)
    let length = if ax == 0 && by == 0 { (a * a + b * b).sqrt() } else { 1.0 }
    (length, a / length, b / length, ax, by)
  }
  let transverse = @math.scalbn(radius * length, st_exp)
  let axial = @math.scalbn(c, ct_exp)
  let norm = (transverse * transverse + axial * axial).sqrt()
  Ok({
    theta: @math.atan2(transverse, axial),
    phi: @math.atan2(@math.scalbn(sp, sp_exp), @math.scalbn(cp, cp_exp)),
    grid_index: 0,
    grid_count: 0,
    ring: (0, 0),
    side: None,
    st: radius * length / norm,
    ct: c / norm,
    st_exp,
    ct_exp,
    cp_exp,
    sp_exp,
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
/// Advance exp(i*m*phi). If one azimuth component has a deferred exponent,
/// the other one is exactly +/-1 at working precision. Relative corrections
/// to the small component are O((m*offset)^2), below binary64 even at m=64.
fn Direction::next_phase(
  self : Direction,
  order : Int32,
  c : Double,
  s : Double,
) -> (Double, Double, Int32, Int32) {
  if self.grid_count != 0 {
    let (x, y) = grid_phase(order * self.grid_index, self.grid_count)
    return (x, y, 0, 0)
  }
  if self.cp_exp != 0 || self.sp_exp != 0 {
    let (k, offset, shift) = if self.cp_exp != 0 {
      (if self.sp > 0.0 { 1 } else { -1 }, -self.sp * self.cp, self.cp_exp)
    } else {
      (if self.cp > 0.0 { 0 } else { 2 }, self.cp * self.sp, self.sp_exp)
    }
    let (x, y) = quarter_turn(k * order, 1.0, order.to_double() * offset)
    return if k * order % 2 == 0 { (x, y, 0, shift) } else { (x, y, shift, 0) }
  }
  (self.cp * c - self.sp * s, self.sp * c + self.cp * s, 0, 0)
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
  ring~ : (Int32, Int32) = (0, 0),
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
    st_exp: 0,
    ct_exp: 0,
    cp_exp: 0,
    sp_exp: 0,
    grid_index: index,
    grid_count: count,
    ring,
    side: None,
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
