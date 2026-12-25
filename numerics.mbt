///|
/// Neumaier compensation: retain the low part lost when adding two terms.
fn sum_error(sum : Double, term : Double) -> Double {
  let next = sum + term
  if sum.abs() >= term.abs() {
    sum - next + term
  } else {
    term - next + sum
  }
}

///|
/// Reserve headroom for sums, and delay subnormal rounding until the result.
fn accumulation_scale(peak : Double) -> Double {
  if peak > 1.0e300 {
    0x1.0p-16
  } else if peak < 1.0e-280 {
    0x1.0p128
  } else {
    1.0
  }
}

///|
fn Spectrum::synthesis_scale(self : Spectrum, first : Int32) -> Double {
  let mut peak = 0.0
  for i in first..<self.size() {
    peak = @cmp.maximum(peak, self.coefficients[i].abs())
  }
  accumulation_scale(peak)
}

///|
/// A single common exponent cannot both protect a huge term and preserve
/// a subnormal one. If both are present, exploit linearity: evaluate the
/// small part separately so it survives zeros or cancellation in the rest.
/// No extra arrays on the ordinary path. Callers have already checked shape
/// and finiteness; the small part is far too small to overflow on addition.
fn[T] linear_parts(
  values : Array[Double],
  scale : Double,
  compute : (Array[Double], Double) -> Result[T, HarmonicError],
  add : (T, T) -> T,
) -> Result[T, HarmonicError] {
  if scale == 0x1.0p128 || !values.any(fn(x) { x != 0.0 && x.abs() < 1.0e-280 }) {
    return compute(values, scale)
  }
  let high = values.copy()
  let low = Array::make(values.length(), 0.0)
  for i in 0..<values.length() {
    if values[i].abs() < 1.0e-280 {
      low[i] = values[i]
      high[i] = 0.0
    }
  }
  let first = match compute(high, scale) {
    Ok(a) => a
    Err(e) => return Err(e)
  }
  match compute(low, 0x1.0p128) {
    Ok(b) => Ok(add(first, b))
    Err(e) => Err(e)
  }
}

///|
/// Both arguments are fresh, equal-sized results, not caller storage.
fn merge_parts(high : Array[Double], low : Array[Double]) -> Array[Double] {
  for i in 0..<high.length() {
    high[i] += low[i]
  }
  high
}
