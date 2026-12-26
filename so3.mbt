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
  let (x, y, z) = self.cartesian()
  let (ca, sa) = rotation_phase(a, 1)
  let (cb, sb) = rotation_phase(b, 1)
  let (cg, sg) = rotation_phase(g, 1)
  let (u, v) = rotate_pair(cg, sg, x, y)
  let (w, h) = rotate_pair(cb, -sb, u, z)
  let (r, t) = rotate_pair(ca, sa, w, v)
  Direction::from_cartesian(r, t, h)
}

///|
/// Active y rotation through exp(beta G_l), evaluated by bounded Taylor steps.
/// Each step has ||h G_l||_infinity < 1/2. Allow enough powers of the
/// generator to reach distant orders even when the initial band is sparse.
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
  // Factor out a half turn rather than recovering tiny near-pi entries
  // by cancellation across a long series of steps. Keep the sine of the
  // original angle: subtracting a rounded PI would lose the small offset.
  let flipped = beta.abs() > @math.PI / 2.0
  let angle = if flipped {
    @math.atan2(-@math.sin(beta), -@math.cos(beta))
  } else {
    beta
  }
  let root_two = 2.0.sqrt()
  // At a quarter turn the input x-reflection becomes a z-reflection.
  // Propagate even and odd |m| separately; their allowed outputs are
  // disjoint. Never subtract a large forbidden mode from a small one.
  let groups = if beta.abs() == @math.PI / 2.0 { 2 } else { 1 }
  for l in 2..<=self.degree {
    // Scaling an entire band down to provide headroom must not erase a
    // subnormal input in an unrelated order. Use linearity only when needed.
    let mut tiny = false
    let mut normal = false
    for m in -l..<=l {
      let a = values[index_of(l, m)].abs()
      tiny = tiny || (a != 0.0 && a < 1.0e-280)
      normal = normal || a >= 1.0e-280
      values[index_of(l, m)] = 0.0
    }
    let split = tiny && normal
    let passes = if split { 2 * groups } else { groups }
    for pass in 0..<passes {
      let group = pass % groups
      let input = fn(m : Int32) {
        let v = self.coefficients[index_of(l, m)]
        if m.abs() % groups == group &&
          (!split || (v.abs() < 1.0e-280) == (pass >= groups)) {
          v
        } else {
          0.0
        }
      }
      let n = 2 * l + 1
      // The generator is real: its real and imaginary subspaces never mix.
      // A shared exponent can erase the weaker subspace before the first step.
      let mut real_peak = input(0).abs()
      let mut imag_peak = 0.0
      for m = 1; m <= l; m = m + 1 {
        real_peak = @cmp.maximum(real_peak, input(m).abs())
        imag_peak = @cmp.maximum(imag_peak, input(-m).abs())
      }
      if real_peak == 0.0 && imag_peak == 0.0 {
        continue
      }
      // Reserve headroom for G without dividing a huge coefficient down
      // to unity: a small power of h may underflow before rescaling back.
      let real_scale = accumulation_scale(real_peak)
      let imag_scale = accumulation_scale(imag_peak)
      // Complex expansion a_m=(c_m-i*c_-m)/sqrt(2); a_-m=(-1)^m conj(a_m).
      let re = Array::make(n, 0.0)
      let im = Array::make(n, 0.0)
      re[l] = input(0) * real_scale
      for m = 1; m <= l; m = m + 1 {
        let sign = if m % 2 == 0 { 1.0 } else { -1.0 }
        re[l + m] = input(m) * real_scale / root_two
        im[l + m] = -input(-m) * imag_scale / root_two
        re[l - m] = sign * re[l + m]
        im[l - m] = -sign * im[l + m]
      }
      // G[m,m+1]=sqrt((l-m)(l+m+1))/2, G[m,m-1]=-G[m-1,m].
      let edge = Array::make(n - 1, 0.0)
      for i = 0; i < n - 1; i = i + 1 {
        let m = i - l
        edge[i] = 0.5 * ((l - m) * (l + m + 1)).to_double().sqrt()
      }
      let steps = @cmp.maximum(
        1,
        (2.0 * (l + 1).to_double() * angle.abs()).ceil().to_int(),
      )
      let h = angle / steps.to_double()
      let term_re = Array::make(n, 0.0)
      let term_im = Array::make(n, 0.0)
      let next_re = Array::make(n, 0.0)
      let next_im = Array::make(n, 0.0)
      for step = 0; step < steps; step = step + 1 {
        for i = 0; i < n; i = i + 1 {
          term_re[i] = re[i]
          term_im[i] = im[i]
        }
        // One multiplication moves only one order. A bound on the norm
        // of the tail alone does not protect a weak component at distance l.
        // Allow 18 further terms and check both parities before stopping.
        let mut quiet = 0
        for k = 1; k <= l + 18; k = k + 1 {
          let divisor = k.to_double()
          for i = 0; i < n; i = i + 1 {
            let upper_re = if i + 1 < n {
              edge[i] * term_re[i + 1]
            } else {
              0.0
            }
            let lower_re = if i > 0 {
              edge[i - 1] * term_re[i - 1]
            } else {
              0.0
            }
            let upper_im = if i + 1 < n {
              edge[i] * term_im[i + 1]
            } else {
              0.0
            }
            let lower_im = if i > 0 {
              edge[i - 1] * term_im[i - 1]
            } else {
              0.0
            }
            next_re[i] = (upper_re - lower_re) * h / divisor
            next_im[i] = (upper_im - lower_im) * h / divisor
          }
          let mut changed = k < 18
          for i = 0; i < n; i = i + 1 {
            term_re[i] = next_re[i]
            term_im[i] = next_im[i]
            let r = re[i] + term_re[i]
            let v = im[i] + term_im[i]
            changed = changed || r != re[i] || v != im[i]
            re[i] = r
            im[i] = v
          }
          quiet = if changed { 0 } else { quiet + 1 }
          if quiet == 2 {
            break
          }
        }
      }
      let real_sign = if flipped && l % 2 == 1 { -1.0 } else { 1.0 }
      let imag_sign = if flipped { -real_sign } else { real_sign }
      if l % groups == group {
        values[index_of(l, 0)] += real_sign * re[l] / real_scale
      }
      for m in 1..<=l {
        if (l + m) % groups == group {
          values[index_of(l, m)] += real_sign *
            re[l + m] *
            root_two /
            real_scale
        }
        if (l + m + 1) % groups == group {
          values[index_of(l, -m)] += -imag_sign *
            im[l + m] *
            root_two /
            imag_scale
        }
      }
    }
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
  match rotation_angle(alpha) {
    Ok(_) => ()
    Err(e) => return Err(e)
  }
  match rotation_angle(beta) {
    Ok(_) => ()
    Err(e) => return Err(e)
  }
  match rotation_angle(gamma) {
    Ok(_) => ()
    Err(e) => return Err(e)
  }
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
