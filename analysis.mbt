///|
/// Orthogonal projection of grid samples onto the grid's declared band limit.
/// Longitude Fourier sums are reused for each ring, then integrated in cos(theta).
/// Non-bandlimited input may alias: use an oversampled grid and convergence checks.
pub fn SphereGrid::analyze(
  self : SphereGrid,
  values : Array[Double],
) -> Result[Spectrum, HarmonicError] {
  analyze_rings(
    self.degree,
    self.nphi,
    self.quadrature.weights,
    fn(i) { self.quadrature.nodes[i] },
    values,
  )
}

///|
/// Both tensor grids use the same Fourier projection; only nodes and
/// quadrature weights differ. Validate even the zero-measure DH pole.
fn analyze_rings(
  degree : Int32,
  nphi : Int32,
  weights : Array[Double],
  node : (Int32) -> Double,
  values : Array[Double],
) -> Result[Spectrum, HarmonicError] {
  let scale = match grid_scale(values, weights, nphi) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  linear_parts(
    values,
    scale,
    fn(v, k) { analyze_part(degree, nphi, weights, node, v, k) },
    fn(a, b) {
      { degree, coefficients: merge_parts(a.coefficients, b.coefficients), }
    },
  )
}

///|
fn analyze_part(
  degree : Int32,
  nphi : Int32,
  weights : Array[Double],
  node : (Int32) -> Double,
  samples : Array[Double],
  scale : Double,
) -> Result[Spectrum, HarmonicError] {
  let result = Array::make((degree + 1) * (degree + 1), 0.0)
  let corrections = Array::make(result.length(), 0.0)
  let dphi = 2.0 * @math.PI / nphi.to_double()
  for ring = 0; ring < weights.length(); ring = ring + 1 {
    if weights[ring] == 0.0 {
      continue
    }
    let cosine = Array::make(degree + 1, 0.0)
    let sine = Array::make(degree + 1, 0.0)
    let cc = Array::make(degree + 1, 0.0)
    let sc = Array::make(degree + 1, 0.0)
    for longitude = 0; longitude < nphi; longitude = longitude + 1 {
      let v = samples[ring * nphi + longitude] * scale * dphi
      for m = 0; m <= degree; m = m + 1 {
        let (c, s) = grid_phase(m * longitude, nphi)
        let ct = v * c
        cc[m] += sum_error(cosine[m], ct)
        cosine[m] += ct
        let st = v * s
        sc[m] += sum_error(sine[m], st)
        sine[m] += st
      }
    }
    let q = normalized_legendre(degree, node(ring)).unwrap()
    let weight = weights[ring]
    for l = 0; l <= degree; l = l + 1 {
      for m = -l; m <= l; m = m + 1 {
        let order = if m < 0 { -m } else { m }
        // Carry the low part across rings: combining it with the high
        // part here loses it before opposite latitudes can cancel.
        let (fourier, low) = if m < 0 {
          (sine[order], sc[order])
        } else {
          (cosine[order], cc[order])
        }
        let normalization = if m == 0 { 1.0 } else { 2.0.sqrt() }
        let i = index_of(l, m)
        let factor = weight * q[index_of(l, order)] * normalization
        let term = factor * fourier
        corrections[i] += sum_error(result[i], term) + factor * low
        result[i] += term
      }
    }
  }
  for i in 0..<result.length() {
    result[i] = (result[i] + corrections[i]) / scale
  }
  Spectrum::new(degree, result)
}

///|
/// Sample then project a user field. The callback is evaluated once per grid node.
pub fn SphereGrid::project(
  self : SphereGrid,
  field : (Direction) -> Double,
) -> Result[Spectrum, HarmonicError] {
  let values = match self.sample(field) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  self.analyze(values)
}
