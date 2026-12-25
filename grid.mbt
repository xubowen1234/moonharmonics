///|
/// Tensor quadrature: ascending cos(theta) rings and increasing uniform longitude.
/// Flat index is ring*nphi+longitude. All sample arrays use exactly this order.
struct SphereGrid {
  degree : Int32
  quadrature : Quadrature
  nphi : Int32
}

///|
/// The minimal product grid for bandlimited degree L uses L+1 rings and 2L+1 longitudes.
pub fn SphereGrid::new(degree : Int32) -> Result[SphereGrid, HarmonicError] {
  SphereGrid::oversampled(degree, degree + 1, 2 * degree + 1)
}

///|
/// Use additional nodes for non-bandlimited fields; exactness is not guaranteed for them.
pub fn SphereGrid::oversampled(
  degree : Int32,
  rings : Int32,
  longitudes : Int32,
) -> Result[SphereGrid, HarmonicError] {
  if !valid_degree(degree) {
    return Err(InvalidDegree(degree))
  }
  if rings < degree + 1 ||
    rings > 256 ||
    longitudes < 2 * degree + 1 ||
    longitudes > 1024 {
    return Err(
      InvalidInput("grid needs L+1..256 rings and 2L+1..1024 longitudes"),
    )
  }
  let quadrature = match gauss_legendre(rings) {
    Ok(q) => q
    Err(e) => return Err(e)
  }
  Ok({ degree, quadrature, nphi: longitudes, })
}

///|
pub fn SphereGrid::degree(self : SphereGrid) -> Int32 {
  self.degree
}

///|
pub fn SphereGrid::rings(self : SphereGrid) -> Int32 {
  self.quadrature.size()
}

///|
pub fn SphereGrid::longitudes(self : SphereGrid) -> Int32 {
  self.nphi
}

///|
pub fn SphereGrid::size(self : SphereGrid) -> Int32 {
  self.rings() * self.nphi
}

///|
pub fn SphereGrid::direction(
  self : SphereGrid,
  index : Int32,
) -> Result[Direction, HarmonicError] {
  if index < 0 || index >= self.size() {
    return Err(InvalidInput("grid index out of range"))
  }
  let x = self.quadrature.nodes[index / self.nphi]
  Ok(grid_direction(@math.acos(x), x, index % self.nphi, self.nphi))
}

///|
pub fn SphereGrid::weight(
  self : SphereGrid,
  index : Int32,
) -> Result[Double, HarmonicError] {
  if index < 0 || index >= self.size() {
    return Err(InvalidInput("grid index out of range"))
  }
  Ok(
    self.quadrature.weights[index / self.nphi] *
    2.0 *
    @math.PI /
    self.nphi.to_double(),
  )
}

///|
/// Sample a callback in documented flat order. Non-finite callback output is rejected.
pub fn SphereGrid::sample(
  self : SphereGrid,
  field : (Direction) -> Double,
) -> Result[Array[Double], HarmonicError] {
  let values = Array::make(self.size(), 0.0)
  for i = 0; i < self.size(); i = i + 1 {
    let value = field(self.direction(i).unwrap())
    if !finite(value) {
      return Err(InvalidInput("sample callback returned non-finite value"))
    }
    values[i] = value
  }
  Ok(values)
}

///|
/// Integral over unit sphere using compensated weighted summation.
pub fn SphereGrid::integrate(
  self : SphereGrid,
  values : Array[Double],
) -> Result[Double, HarmonicError] {
  integrate_rings(values, self.quadrature.weights, self.nphi)
}

///|
/// Exact binary scaling leaves room for Fourier sums and solid angles,
/// and keeps subnormal samples normal until the final rounding step.
fn grid_scale(
  values : Array[Double],
  weights : Array[Double],
  nphi : Int32,
) -> Result[Double, HarmonicError] {
  let size = weights.length() * nphi
  if values.length() != size {
    return Err(ShapeMismatch(size, values.length()))
  }
  let mut peak = 0.0
  for i in 0..<size {
    if !finite(values[i]) {
      return Err(InvalidInput("non-finite grid value"))
    }
    if weights[i / nphi] != 0.0 {
      peak = @cmp.maximum(peak, values[i].abs())
    }
  }
  Ok(accumulation_scale(peak))
}

///|
fn integrate_rings(
  values : Array[Double],
  weights : Array[Double],
  nphi : Int32,
) -> Result[Double, HarmonicError] {
  let scale = match grid_scale(values, weights, nphi) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  linear_parts(
    values,
    scale,
    fn(v, k) { integrate_part(v, weights, nphi, k) },
    fn(a, b) { a + b },
  )
}

///|
fn integrate_part(
  samples : Array[Double],
  weights : Array[Double],
  nphi : Int32,
  scale : Double,
) -> Result[Double, HarmonicError] {
  let mut sum = 0.0
  let mut correction = 0.0
  for ring in 0..<weights.length() {
    if weights[ring] == 0.0 {
      continue
    }
    let weight = weights[ring] * 2.0 * @math.PI / nphi.to_double()
    for j in 0..<nphi {
      let term = samples[ring * nphi + j] * scale * weight
      correction += sum_error(sum, term)
      sum += term
    }
  }
  let integral = (sum + correction) / scale
  if finite(integral) {
    Ok(integral)
  } else {
    Err(InvalidInput("sphere integral overflow"))
  }
}
