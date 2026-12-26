///|
fn rotation_angle(angle : Double) -> Result[Double, HarmonicError] {
  if !finite(angle) || angle.abs() > 1.0e12 {
    return Err(
      InvalidInput("rotation angle must be finite and bounded by 1.0e12"),
    )
  }
  Ok(signed_angle(angle))
}

///|
/// Exact shift in 1/256 turns. A half turn about Y reverses the inner
/// Z rotation. Do not snap nearby angles.
fn axial_shift(a : Double, b : Double, g : Double) -> Int32? {
  if b != 0.0 && b.abs() != @math.PI {
    return None
  }
  let inner = if b == 0.0 { g } else { -g }
  if a == -inner {
    return Some(0)
  }
  let (i, n) = binary_longitude(a)
  let (j, m) = binary_longitude(inner)
  if n == 0 || m == 0 {
    None
  } else {
    Some((i + j) % 256)
  }
}

///|
/// A Cartesian axis or diagonal also identifies an exact meridian.
/// Compare components, not a rounded atan2 or a tolerance around it.
fn Direction::with_exact_octant(self : Direction) -> Direction {
  if self.grid_count != 0 || self.cp_exp != 0 || self.sp_exp != 0 {
    return self
  }
  let k = if self.cp == 0.0 {
    2
  } else if self.sp == 0.0 {
    0
  } else if self.cp.abs() == self.sp.abs() {
    1
  } else {
    return self
  }
  let upper = if self.cp < 0.0 { 4 - k } else { k }
  {
    ..self,
    grid_count: 8,
    grid_index: if self.sp < 0.0 {
      8 - upper
    } else {
      upper
    },
  }
}

///|
/// Reflect the cosine if requested, then add shift/256 turns. The
/// denominator stays bounded by lcm(original count, 256).
fn turn_phase(
  phase : (Int32, Int32),
  shift : Int32,
  flip : Bool,
) -> (Int32, Int32) {
  let (i, count) = phase
  if count == 0 || (shift == 0 && !flip) {
    return phase
  }
  let mut n = count
  while n * shift % 256 != 0 || (flip && n % 2 != 0) {
    n = n * 2
  }
  let origin = i * (n / count)
  let start = if flip { n + n / 2 - origin } else { origin }
  ((start + n * shift / 256) % n, n)
}

///|
/// A signed permutation can move the known XY phase into the (Z,U)
/// plane, U = X or Y. It is not a longitude there. Keep it separate
/// until a later permutation returns that plane to XY.
priv struct SidePhase {
  toward_x : Bool
  phase : (Int32, Int32)
  ring : (Int32, Int32) // inclination from the remaining axis
}

///|
fn SidePhase::axial_turn(
  self : SidePhase,
  shift : Int32,
  flip : Bool,
) -> SidePhase {
  let toward_x = self.toward_x != (shift % 128 == 64)
  // Apply the signed permutation to (+1,+1) to read both output signs.
  let (x, y) = quarter_turn(shift / 64, if flip { -1.0 } else { 1.0 }, 1.0)
  let (u, v) = if toward_x { (x, y) } else { (y, x) }
  let phase = turn_phase(self.phase, 0, flip)
  let (i, n) = phase
  {
    toward_x,
    phase: if u < 0.0 && i != 0 {
      (n - i, n)
    } else {
      phase
    },
    ring: turn_phase(self.ring, 0, v < 0.0),
  }
}

///|
fn Direction::axial_turn(
  self : Direction,
  shift : Int32,
  flip : Bool,
) -> Direction {
  let (index, count) = turn_phase(
    (self.grid_index, self.grid_count),
    shift,
    flip,
  )
  let (cp, sp) = if shift % 64 == 0 {
    quarter_turn(shift / 64, if flip { -self.cp } else { self.cp }, self.sp)
  } else {
    grid_phase(index, count)
  }
  let (ce, se) = if shift % 128 == 64 {
    (self.sp_exp, self.cp_exp)
  } else {
    (self.cp_exp, self.sp_exp)
  }
  let theta = if flip {
    @math.atan2(
      @math.scalbn(self.st, self.st_exp),
      @math.scalbn(-self.ct, self.ct_exp),
    )
  } else {
    self.theta
  }
  {
    ..self,
    theta,
    phi: @math.atan2(@math.scalbn(sp, se), @math.scalbn(cp, ce)),
    ct: if flip {
      -self.ct
    } else {
      self.ct
    },
    cp,
    sp,
    cp_exp: ce,
    sp_exp: se,
    grid_index: index,
    grid_count: count,
    ring: turn_phase(self.ring, 0, flip),
    side: match self.side {
      Some(s) if shift % 64 == 0 => Some(s.axial_turn(shift, flip))
      _ => None
    },
  }
}

///|
/// Ry(±π/2) maps (x,y,z) to (±z,y,∓x). Transport only certified
/// phases; zero tests use the significands, not scaled Cartesian values.
fn Direction::permuted_y(
  self : Direction,
  out : Direction,
  positive : Bool,
) -> Direction {
  let longitude = (self.grid_index, self.grid_count)
  if self.st == 0.0 || self.cp == 0.0 {
    // In the YZ plane the new longitude is ±theta, reflected across
    // the Y axis for a negative turn.
    let (i, n) = self.ring
    let signed = if self.sp < 0.0 && i != 0 { (n - i, n) } else { self.ring }
    let (index, count) = turn_phase(signed, 0, !positive)
    return { ..out, grid_index: index, grid_count: count, ring: (1, 4), }
  }
  if self.ct == 0.0 || self.sp == 0.0 {
    // Equator: cos(theta') = ∓cos(phi). XZ: cos(theta') = ∓sign(x)sin(theta).
    let (i, n) = if self.ct == 0.0 {
      turn_phase(longitude, 0, positive)
    } else {
      let shift = if positive == (self.cp > 0.0) { 64 } else { 192 }
      turn_phase(self.ring, shift, false)
    }
    return { ..out, ring: (@cmp.minimum(i, n - i), n), }
  }
  match self.side {
    Some(s) if s.toward_x => {
      // (z,x) -> (∓x,±z) stays in the same plane.
      let phase = turn_phase(s.phase, if positive { 64 } else { 192 }, false)
      { ..out, side: Some({ ..s, phase, }), }
    }
    Some(s) => {
      // (z,y) -> (±z,y) is once again a longitude.
      let (index, count) = turn_phase(s.phase, 0, !positive)
      {
        ..out,
        grid_index: index,
        grid_count: count,
        ring: turn_phase(s.ring, 0, positive),
      }
    }
    None if self.grid_count != 0 || self.ring.1 != 0 => {
      // (x,y) -> (∓x,y) in the new (z,y) plane.
      let side : SidePhase = {
        toward_x: false,
        phase: turn_phase(longitude, 0, positive),
        ring: turn_phase(self.ring, 0, !positive),
      }
      { ..out, side: Some(side), }
    }
    None => out
  }
}

///|
/// Active right-handed Rz(alpha) Ry(beta) Rz(gamma), applied right to left.
/// Angles are radians. The inverse is (-gamma,-beta,-alpha).
pub fn Direction::rotate_zyz(
  self : Direction,
  alpha : Double,
  beta : Double,
  gamma : Double,
) -> Result[Direction, HarmonicError] {
  let a = match rotation_angle(alpha) {
    Ok(a) => a
    Err(e) => return Err(e)
  }
  let b = match rotation_angle(beta) {
    Ok(b) => b
    Err(e) => return Err(e)
  }
  let g = match rotation_angle(gamma) {
    Ok(g) => g
    Err(e) => return Err(e)
  }
  match axial_shift(a, b, g) {
    Some(0) if b == 0.0 => return Ok(self)
    Some(shift) => {
      let p = self.with_exact_octant()
      if p.grid_count != 0 || shift % 64 == 0 {
        return Ok(p.axial_turn(shift, b != 0.0))
      }
    }
    _ => ()
  }
  // Rotate signed significands with separate exponents. A common scale
  // cannot retain all the bits of minSubnormal / maxDouble, even when
  // the final weighted harmonic is representable.
  let (gi, gn) = binary_longitude(g)
  let meridian = self.with_exact_octant()
  let quarter_y = b.abs() == @math.PI / 2.0
  let exact_inner = gn != 0 &&
    (meridian.grid_count != 0 || (quarter_y && gi % 64 == 0))
  let start = if exact_inner && gi != 0 {
    meridian.axial_turn(gi, false)
  } else {
    meridian
  }
  let (st, e) = polar_factors(start.st)
  let radius = (st, e + start.st_exp)
  let x = rotation_product(radius, start.cp, start.cp_exp)
  let y = rotation_product(radius, start.sp, start.sp_exp)
  let z = rotation_product((1.0, 0), start.ct, start.ct_exp)
  let (u, v) = if exact_inner { (x, y) } else { turn_components(g, x, y) }
  let (w, h) = turn_components(-b, u, z)
  let (ai, an) = binary_longitude(a)
  let permutation = exact_inner && quarter_y
  let octant = w.0 == 0.0 ||
    v.0 == 0.0 ||
    (w.1 == v.1 && w.0.abs() == v.0.abs())
  if an != 0 && (permutation || octant) {
    let middle = rotated_direction(w, v, h)
    let node = if permutation {
      start.permuted_y(middle, b > 0.0)
    } else {
      middle
    }
    let before = if octant { node.with_exact_octant() } else { node }
    if ai == 0 {
      return Ok(before)
    }
    if before.grid_count != 0 || (permutation && ai % 64 == 0) {
      return Ok(before.axial_turn(ai, false))
    }
  }
  let (r, t) = turn_components(a, w, v)
  Ok(rotated_direction(r, t, h))
}

///|
fn rotation_product(
  x : (Double, Int32),
  factor : Double,
  shift : Int32,
) -> (Double, Int32) {
  let (m, e) = polar_factors(factor)
  (x.0 * m, x.1 + e + shift)
}

///|
fn rotation_sum(x : (Double, Int32), y : (Double, Int32)) -> (Double, Int32) {
  if x.0 == 0.0 {
    return y
  }
  if y.0 == 0.0 {
    return x
  }
  let e = @cmp.maximum(x.1, y.1)
  let (m, shift) = polar_factors(
    @math.scalbn(x.0, x.1 - e) + @math.scalbn(y.0, y.1 - e),
  )
  (m, e + shift)
}

///|
fn turn_components(
  angle : Double,
  x : (Double, Int32),
  y : (Double, Int32),
) -> ((Double, Int32), (Double, Int32)) {
  let (c, s) = rotation_phase(angle, 1)
  (
    rotation_sum(rotation_product(x, c, 0), rotation_product(y, -s, 0)),
    rotation_sum(rotation_product(x, s, 0), rotation_product(y, c, 0)),
  )
}

///|
/// Keep a deferred exponent only when the complementary trig factor is
/// indistinguishable from +/-1, as required by next_phase.
fn normalized_component(m : Double, e : Int32) -> (Double, Int32) {
  if m == 0.0 || e > -900 {
    (@math.scalbn(m, e), 0)
  } else {
    (m, e)
  }
}

///|
fn rotated_direction(
  x : (Double, Int32),
  y : (Double, Int32),
  z : (Double, Int32),
) -> Direction {
  let e = if x.0 == 0.0 {
    y.1
  } else if y.0 == 0.0 {
    x.1
  } else {
    @cmp.maximum(x.1, y.1)
  }
  let a = @math.scalbn(x.0, x.1 - e)
  let b = @math.scalbn(y.0, y.1 - e)
  let length = (a * a + b * b).sqrt()
  let (cp, ce) = if length == 0.0 {
    (1.0, 0)
  } else {
    normalized_component(x.0 / length, x.1 - e)
  }
  let (sp, se) = if length == 0.0 {
    (0.0, 0)
  } else {
    normalized_component(y.0 / length, y.1 - e)
  }
  let r = @math.scalbn(length, e)
  let h = @math.scalbn(z.0, z.1)
  let norm = (r * r + h * h).sqrt()
  let (st, st_exp) = normalized_component(length / norm, e)
  let (ct, ct_exp) = normalized_component(z.0 / norm, z.1)
  {
    theta: @math.atan2(r, h),
    phi: @math.atan2(@math.scalbn(sp, se), @math.scalbn(cp, ce)),
    st,
    ct,
    cp,
    sp,
    st_exp,
    ct_exp,
    cp_exp: ce,
    sp_exp: se,
    grid_index: 0,
    grid_count: 0,
    ring: (0, 0),
    side: None,
  }
}

///|
/// Active Y rotation. Build each real Wigner block by increasing degree
/// from the endpoint m = l, not by cancellation between large Taylor
/// iterates. Storage is quadratic; the sum over (l,m,n) is cubic.
pub fn Spectrum::rotate_y(
  self : Spectrum,
  angle : Double,
) -> Result[Spectrum, HarmonicError] {
  let beta = match rotation_angle(angle) {
    Ok(a) => a
    Err(e) => return Err(e)
  }
  if beta == 0.0 {
    return Ok(self)
  }
  let values = self.values()
  if beta.abs() == @math.PI {
    // (x,y,z) -> (-x,y,-z): a sine mode has one extra sign flip.
    for l in 1..<=self.degree {
      for m in -l..<=l {
        if (l % 2 == 1) != (m < 0) {
          values[index_of(l, m)] *= -1.0
        }
      }
    }
    return Spectrum::new(self.degree, values)
  }
  if self.degree >= 1 {
    let (c, s) = rotation_phase(beta, 1)
    let (x, z) = rotate_pair(c, s, values[3], values[2])
    values[3] = x
    values[2] = z
  }
  if self.degree < 2 {
    return Spectrum::new(self.degree, values)
  }
  let (c, sine) = rotation_phase(beta, 1)
  // Each (m,n) chain shares sin(beta)^(m-n). For tiny angles keep
  // that power separate. Bound the scaled sine by 1/128 so that the
  // recurrence does not amplify intermediate mantissas beyond range.
  let (mantissa, exponent) = polar_factors(sine)
  let (s, shift) = if exponent == 0 {
    (sine, 0)
  } else {
    (mantissa / 128.0, exponent + 7)
  }
  let sums = Array::makei(values.length(), fn(_) { PolarSum::new() })
  // Reserve headroom on the matrix side, never by shrinking a tiny input.
  let scale = 0x1.0p-12
  let add = fn(l : Int32, m : Int32, n : Int32, weight : Double, exp : Int32) {
    sums[index_of(l, m)].product(
      self.coefficients[index_of(l, n)],
      weight * scale,
      exp,
    )
  }
  // The (0,0) chain is the ordinary Legendre polynomial.
  let mut p0 = 1.0
  let mut p1 = c
  for l in 2..<=self.degree {
    let j = l.to_double()
    let p = ((2.0 * j - 1.0) * c * p1 - (j - 1.0) * p0) / j
    add(l, 0, 0, p, 0)
    p0 = p1
    p1 = p
  }
  for m in 1..<=self.degree {
    // Endpoint row: sqrt(C(2m,m-n)) * (-sin(beta)/2)^(m-n)
    // times cos(beta/2)^(2n) +/- (-1)^n sin(beta/2)^(2n).
    // Evolve the sum and difference directly for near-quarter turns.
    let weights = Array::make(m + 1, 1.0)
    for n = m; n > 0; n = n - 1 {
      weights[n - 1] = weights[n] *
        (-0.5 * s) *
        ((m + n).to_double() / (m - n + 1).to_double()).sqrt()
    }
    // Near a quarter turn, propagate the real sum and difference so that
    // parity zeros stay zero. Elsewhere one half-angle power can be far
    // smaller than the other: propagate the two signed columns separately.
    let paired = c.abs() < 0.001
    let big = (1.0 + c.abs()) * 0.5
    let small = 0.25 * sine * sine / big
    let (p, q) = if c >= 0.0 { (big, small) } else { (small, big) }
    let mut first = if paired { 2.0 } else { 1.0 }
    let mut second = if paired { 0.0 } else { 1.0 }
    for n in 0..<=m {
      if n > 0 {
        if paired {
          let next = 0.5 * (first + c * second)
          second = 0.5 * (second + c * first)
          first = next
        } else {
          first *= p
          second *= -q
        }
      }
      let (re, im) = if n == 0 {
        (2.0.sqrt(), 0.0)
      } else if paired && n % 2 != 0 {
        (second, first)
      } else {
        (first, second)
      }
      let mut u = weights[n] * re
      let mut v = weights[n] * im
      let mut old_c = 0.0
      let mut old_s = 0.0
      let mut prev = 0.0
      let exp = (m - n) * shift
      let sign = if (m - n) % 2 == 0 { 1.0 } else { -1.0 }
      for l in m..<=self.degree {
        if l > m {
          // The signed-m recurrence couples the real sum/difference
          // only through mn. It preserves exact parity when cos(beta)=0.
          let j = l.to_double()
          let norm = ((l - m) * (l + m) * (l - n) * (l + n)).to_double().sqrt()
          let a = j * (2.0 * j - 1.0) / norm
          let b = (m * n).to_double() / (j * (j - 1.0))
          let d = j * prev / ((j - 1.0) * norm)
          let next_u = if paired {
            a * (c * u - b * v)
          } else {
            a * ((c - b) * u)
          }
          let next_v = if paired {
            a * (c * v - b * u)
          } else {
            a * ((c + b) * v)
          }
          let before_u = u
          let before_v = v
          u = next_u - d * old_c
          v = next_v - d * old_s
          old_c = before_u
          old_s = before_v
          prev = norm
        }
        if l < 2 {
          continue
        }
        let (cosine, sinus) = if m == n && c.abs() == 1.0 {
          // Keep the exact limiting diagonal when cos(beta) rounds to +/-1.
          let unit = if c < 0.0 && l % 2 == 1 { -1.0 } else { 1.0 }
          (unit, if c < 0.0 { -unit } else { unit })
        } else if paired || n == 0 {
          (u, v)
        } else {
          (u + v, u - v)
        }
        add(l, m, n, cosine, exp)
        if n > 0 {
          add(l, -m, -n, sinus, exp)
        }
        // D(-beta) = transpose D(beta); use the same rounded magnitude.
        if m != n {
          add(l, n, m, sign * cosine, exp)
          if n > 0 {
            add(l, -n, -m, sign * sinus, exp)
          }
        }
      }
    }
  }
  for i in 4..<values.length() {
    values[i] = sums[i].result(scale)
  }
  Spectrum::new(self.degree, values)
}

///|
/// General active SO(3) rotation Rz(alpha) Ry(beta) Rz(gamma).
/// The resulting field is g(d)=f(R^-1 d); no resampling or order truncation.
pub fn Spectrum::rotate_zyz(
  self : Spectrum,
  alpha : Double,
  beta : Double,
  gamma : Double,
) -> Result[Spectrum, HarmonicError] {
  // Validate every angle before any arithmetic, including zero spectra.
  let a = match rotation_angle(alpha) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let b = match rotation_angle(beta) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let g = match rotation_angle(gamma) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  // Combine exact rotations before a cancelling intermediate can overflow.
  if axial_shift(a, b, g) is Some(shift) {
    let start = if b == 0.0 {
      self
    } else {
      match self.rotate_y(b) {
        Ok(s) => s
        Err(e) => return Err(e)
      }
    }
    if shift == 0 {
      return Ok(start)
    }
    return start.rotate_z(shift.to_double() * (@math.PI / 128.0))
  }
  if a == 0.0 && g == 0.0 {
    return self.rotate_y(beta)
  }
  // The three orthogonal steps preserve each band's norm, but a single
  // intermediate coordinate can exceed Double.max_value or round to zero.
  // Keep headroom for sqrt(2*l+1) <= sqrt(129). Never shrink a subnormal
  // along with a large neighbour: rotate the low part separately by linearity.
  let scales = Array::make(self.degree + 1, 1.0)
  let separate = Array::make(self.degree + 1, false)
  let mut split = false
  for l in 1..<=self.degree {
    for i in (l * l)..<((l + 1) * (l + 1)) {
      let v = self.coefficients[i].abs()
      if v > 0x1.0p1018 {
        scales[l] = 0x1.0p-6
        separate[l] = true
        split = true
      } else if v != 0.0 && v < 0x1.0p-900 {
        separate[l] = true
        split = true
      }
    }
  }
  if !split {
    return self.rotate_steps(alpha, beta, gamma)
  }
  let main = self.values()
  let low = Array::make(main.length(), 0.0)
  let mut tiny = false
  for l in 1..<=self.degree {
    for i in (l * l)..<((l + 1) * (l + 1)) {
      if separate[l] && main[i] != 0.0 && main[i].abs() < 0x1.0p-500 {
        low[i] = main[i] * 0x1.0p512
        main[i] = 0.0
        tiny = true
      } else {
        main[i] *= scales[l]
      }
    }
  }
  let hi : Spectrum = { degree: self.degree, coefficients: main, }
  let out = match hi.rotate_steps(alpha, beta, gamma) {
    Ok(s) => s.values()
    Err(e) => return Err(e)
  }
  let tail = if tiny {
    let lo : Spectrum = { degree: self.degree, coefficients: low, }
    match lo.rotate_steps(alpha, beta, gamma) {
      Ok(s) => s.coefficients
      Err(e) => return Err(e)
    }
  } else {
    low
  }
  for l in 1..<=self.degree {
    for i in (l * l)..<((l + 1) * (l + 1)) {
      out[i] = out[i] / scales[l] + tail[i] * 0x1.0p-512
    }
  }
  Spectrum::new(self.degree, out)
}

///|
fn Spectrum::rotate_steps(
  self : Spectrum,
  alpha : Double,
  beta : Double,
  gamma : Double,
) -> Result[Spectrum, HarmonicError] {
  let first = match self.rotate_z(gamma) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let second = match first.rotate_y(beta) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  second.rotate_z(alpha)
}
