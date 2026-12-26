///|
/// Reconstruct one scalar using compensated summation. Overflow is an error.
pub fn Spectrum::evaluate(
  self : Spectrum,
  direction : Direction,
) -> Result[Double, HarmonicError] {
  let scale = self.synthesis_scale(0)
  linear_parts(
    self.coefficients,
    scale,
    fn(a, k) { self.evaluate_part(direction, a, k) },
    fn(a, b) { a + b },
  )
}

///|
fn Spectrum::evaluate_part(
  self : Spectrum,
  direction : Direction,
  coeffs : Array[Double],
  scale : Double,
) -> Result[Double, HarmonicError] {
  let tiny = Array::make(coeffs.length(), 0.0)
  let terms = basis_terms(
    self.degree,
    direction,
    fn(i) { coeffs[i] * scale },
    tiny=Some(tiny),
  )
  let total = PolarSum::new()
  for i in 0..<terms.length() {
    total.add(terms[i], tiny[i])
  }
  let sum = total.result(scale)
  if !finite(sum) {
    Err(InvalidInput("synthesis overflow"))
  } else {
    Ok(sum)
  }
}

///|
/// Reconstruct independent arbitrary directions, preserving input order.
pub fn Spectrum::evaluate_many(
  self : Spectrum,
  directions : Array[Direction],
) -> Result[Array[Double], HarmonicError] {
  let output = Array::make(directions.length(), 0.0)
  for i = 0; i < directions.length(); i = i + 1 {
    output[i] = match self.evaluate(directions[i]) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
  }
  Ok(output)
}

///|
/// Separable synthesis on a tensor grid. Legendre factors are reused per ring.
pub fn Spectrum::synthesize(
  self : Spectrum,
  grid : SphereGrid,
) -> Result[Array[Double], HarmonicError] {
  if self.degree > grid.degree {
    return Err(InvalidInput("grid band limit is below spectrum degree"))
  }
  self.synthesize_rings(grid.rings(), grid.nphi, fn(i) {
    grid.quadrature.nodes[i]
  })
}

///|
/// Keep the low parts through both the latitude and longitude sums, since
/// one large Fourier amplitude may cancel another only at the last step.
fn Spectrum::synthesize_rings(
  self : Spectrum,
  rings : Int32,
  nphi : Int32,
  node : (Int32) -> Double,
) -> Result[Array[Double], HarmonicError] {
  let scale = self.synthesis_scale(0)
  linear_parts(
    self.coefficients,
    scale,
    fn(a, k) { self.synthesize_part(rings, nphi, node, a, k) },
    merge_parts,
  )
}

///|
fn Spectrum::synthesize_part(
  self : Spectrum,
  rings : Int32,
  nphi : Int32,
  node : (Int32) -> Double,
  coeffs : Array[Double],
  scale : Double,
) -> Result[Array[Double], HarmonicError] {
  let result = Array::make(rings * nphi, 0.0)
  for ring in 0..<rings {
    let q = normalized_legendre(self.degree, node(ring)).unwrap()
    let high = Array::make(2 * self.degree + 1, 0.0)
    let low = Array::make(high.length(), 0.0)
    for l in 0..<=self.degree {
      for m in -l..<=l {
        let order = if m < 0 { -m } else { m }
        let norm = if m == 0 { 1.0 } else { 2.0.sqrt() }
        let term = coeffs[index_of(l, m)] *
          scale *
          (norm * q[index_of(l, order)])
        let i = self.degree + m
        low[i] += sum_error(high[i], term)
        high[i] += term
      }
    }
    for j in 0..<nphi {
      let mut value = high[self.degree]
      let mut correction = low[self.degree]
      for m in 1..<=self.degree {
        let (c, s) = grid_phase(m * j, nphi)
        let pos = self.degree + m
        let neg = self.degree - m
        let cosine = high[pos] * c
        let sine = high[neg] * s
        correction += sum_error(value, cosine) + low[pos] * c
        value += cosine
        correction += sum_error(value, sine) + low[neg] * s
        value += sine
      }
      value = (value + correction) / scale
      if !finite(value) {
        return Err(InvalidInput("grid synthesis overflow"))
      }
      result[ring * nphi + j] = value
    }
  }
  Ok(result)
}
