///|
fn Spectrum::scaled_power(
  self : Spectrum,
  first : Int32,
  last : Int32,
  gradient : Bool,
) -> (Double, Double) {
  let mut scale = 0.0
  for i in (first * first)..<((last + 1) * (last + 1)) {
    scale = @cmp.maximum(scale, self.coefficients[i].abs())
  }
  if scale == 0.0 {
    return (0.0, 0.0)
  }
  let mut sum = 0.0
  let mut correction = 0.0
  for l in first..<(last + 1) {
    let factor = if gradient { (l * (l + 1)).to_double() } else { 1.0 }
    for i in (l * l)..<((l + 1) * (l + 1)) {
      let v = self.coefficients[i] / scale
      let term = v * v * factor - correction
      let next = sum + term
      correction = next - sum - term
      sum = next
    }
  }
  (scale, sum)
}

///|
/// Sum of squared coefficients per degree; orthonormal normalization makes this energy.
pub fn Spectrum::band_power(
  self : Spectrum,
) -> Result[Array[Double], HarmonicError] {
  let power = Array::make(self.degree + 1, 0.0)
  for l = 0; l <= self.degree; l = l + 1 {
    let (scale, squared) = self.scaled_power(l, l, false)
    let sum = scale * (scale * squared)
    if !finite(sum) {
      return Err(InvalidInput("band energy overflow"))
    }
    power[l] = sum
  }
  Ok(power)
}

///|
/// Integral of f^2 over the unit sphere (not a sample average).
pub fn Spectrum::energy(self : Spectrum) -> Result[Double, HarmonicError] {
  let (scale, squared) = self.scaled_power(0, self.degree, false)
  let total = scale * (scale * squared)
  if !finite(total) {
    Err(InvalidInput("total energy overflow"))
  } else {
    Ok(total)
  }
}

///|
pub fn Spectrum::mean(self : Spectrum) -> Double {
  self.coefficients[0] / (4.0 * @math.PI).sqrt()
}

///|
/// RMS with respect to uniform solid angle, not unweighted latitude samples.
pub fn Spectrum::rms(self : Spectrum) -> Result[Double, HarmonicError] {
  // RMS can be representable even when the squared energy is not.
  let (scale, squared) = self.scaled_power(0, self.degree, false)
  let result = scale * (squared / (4.0 * @math.PI)).sqrt()
  if finite(result) {
    Ok(result)
  } else {
    Err(InvalidInput("spectrum RMS overflow"))
  }
}

///|
/// H1 seminorm squared, integral |surface-gradient f|^2.
pub fn Spectrum::gradient_energy(
  self : Spectrum,
) -> Result[Double, HarmonicError] {
  let (scale, squared) = self.scaled_power(1, self.degree, true)
  let total = scale * (scale * squared)
  if !finite(total) {
    Err(InvalidInput("gradient energy overflow"))
  } else {
    Ok(total)
  }
}

///|
/// L2 distance between equal-bandlimit spectra.
pub fn Spectrum::distance(
  self : Spectrum,
  other : Spectrum,
) -> Result[Double, HarmonicError] {
  if self.degree != other.degree {
    return Err(ShapeMismatch(self.size(), other.size()))
  }
  let mut scale = 0.0
  let mut sum = 1.0
  // Scaled sum of squares avoids intermediate squaring overflow.
  for i = 0; i < self.size(); i = i + 1 {
    let value = (self.coefficients[i] - other.coefficients[i]).abs()
    if !finite(value) {
      return Err(InvalidInput("distance subtraction overflow"))
    }
    if value != 0.0 {
      if scale < value {
        let ratio = scale / value
        sum = 1.0 + sum * ratio * ratio
        scale = value
      } else {
        let ratio = value / scale
        sum = sum + ratio * ratio
      }
    }
  }
  let answer = scale * sum.sqrt()
  if !finite(answer) {
    Err(InvalidInput("distance overflow"))
  } else {
    Ok(answer)
  }
}

///|
/// Relative Parseval defect for samples believed to represent this bandlimited spectrum.
pub fn Spectrum::parseval_defect(
  self : Spectrum,
  grid : SphereGrid,
  values : Array[Double],
) -> Result[Double, HarmonicError] {
  if values.length() != grid.size() {
    return Err(ShapeMismatch(grid.size(), values.length()))
  }
  let (coefficient_scale, power) = self.scaled_power(0, self.degree, false)
  let mut scale = @cmp.maximum(1.0, coefficient_scale)
  for v in values {
    if !finite(v) {
      return Err(InvalidInput("nonfinite sample"))
    }
    scale = @cmp.maximum(scale, v.abs())
  }
  let squared = values.map(fn(v) {
    let normalized = v / scale
    normalized * normalized
  })
  let sampled = match grid.integrate(squared) {
    Ok(e) => e
    Err(e) => return Err(e)
  }
  let ratio = coefficient_scale / scale
  let exact = ratio * (ratio * power)
  let unit = 1.0 / scale
  let divisor = @cmp.maximum(unit * unit, exact)
  if divisor == 0.0 {
    return Err(InvalidInput("Parseval defect overflow"))
  }
  let defect = (sampled - exact).abs() / divisor
  if finite(defect) {
    Ok(defect)
  } else {
    Err(InvalidInput("Parseval defect overflow"))
  }
}
