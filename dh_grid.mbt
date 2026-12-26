///|
/// Driscoll-Healy equiangular samples, with 2(L+1) rings and longitudes.
/// theta_j=pi*j/(2(L+1)); phi_k=pi*k/(L+1). The south pole is omitted.
struct DriscollHealyGrid {
  degree : Int32
  weights : Array[Double]
  n : Int32
}

///|
/// Create a DH sampling grid for bandlimited fields of degree at most L.
pub fn DriscollHealyGrid::new(
  degree : Int32,
) -> Result[DriscollHealyGrid, HarmonicError] {
  if !valid_degree(degree) {
    return Err(InvalidDegree(degree))
  }
  let n = degree + 1
  let weights = Array::make(2 * n, 0.0)
  for j = 0; j < 2 * n; j = j + 1 {
    if j > n {
      weights[j] = weights[2 * n - j]
      continue
    }
    let theta = @math.PI * j.to_double() / (2 * n).to_double()
    let mut sum = 0.0
    let mut correction = 0.0
    for k = 0; k < n; k = k + 1 {
      let odd = (2 * k + 1).to_double()
      let term = @math.sin(odd * theta) / odd - correction
      let next = sum + term
      correction = next - sum - term
      sum = next
    }
    let weight = 2.0 / n.to_double() * @math.sin(theta) * sum
    if !finite(weight) || weight < -1.0e-14 {
      return Err(InvalidInput("Driscoll-Healy quadrature construction failed"))
    }
    weights[j] = if weight < 0.0 { 0.0 } else { weight }
  }
  Ok({ degree, weights, n, })
}

///|
pub fn DriscollHealyGrid::degree(self : DriscollHealyGrid) -> Int32 {
  self.degree
}

///|
pub fn DriscollHealyGrid::rings(self : DriscollHealyGrid) -> Int32 {
  2 * self.n
}

///|
pub fn DriscollHealyGrid::longitudes(self : DriscollHealyGrid) -> Int32 {
  2 * self.n
}

///|
pub fn DriscollHealyGrid::size(self : DriscollHealyGrid) -> Int32 {
  4 * self.n * self.n
}

///|
pub fn DriscollHealyGrid::direction(
  self : DriscollHealyGrid,
  index : Int32,
) -> Result[Direction, HarmonicError] {
  if index < 0 || index >= self.size() {
    return Err(InvalidInput("grid index out of range"))
  }
  let ring = index / self.longitudes()
  let longitude = index % self.longitudes()
  let theta = if ring == self.n {
    @math.PI / 2.0
  } else {
    @math.PI * ring.to_double() / (2 * self.n).to_double()
  }
  Ok(
    grid_direction(
      theta,
      grid_phase(ring, 4 * self.n).0,
      longitude,
      self.longitudes(),
      ring=(ring, 4 * self.n),
    ),
  )
}

///|
pub fn DriscollHealyGrid::weight(
  self : DriscollHealyGrid,
  index : Int32,
) -> Result[Double, HarmonicError] {
  if index < 0 || index >= self.size() {
    return Err(InvalidInput("grid index out of range"))
  }
  let ring = index / self.longitudes()
  Ok(self.weights[ring] * 2.0 * @math.PI / self.longitudes().to_double())
}

///|
pub fn DriscollHealyGrid::sample(
  self : DriscollHealyGrid,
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
pub fn DriscollHealyGrid::integrate(
  self : DriscollHealyGrid,
  values : Array[Double],
) -> Result[Double, HarmonicError] {
  integrate_rings(values, self.weights, self.longitudes())
}

///|
/// Analyze DH samples using the exact equiangular sampling quadrature.
pub fn DriscollHealyGrid::analyze(
  self : DriscollHealyGrid,
  values : Array[Double],
) -> Result[Spectrum, HarmonicError] {
  let nphi = self.longitudes()
  analyze_rings(
    self.degree,
    nphi,
    self.weights,
    fn(ring) { grid_phase(ring, 2 * nphi).0 },
    values,
  )
}

///|
pub fn DriscollHealyGrid::project(
  self : DriscollHealyGrid,
  field : (Direction) -> Double,
) -> Result[Spectrum, HarmonicError] {
  let values = match self.sample(field) {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  self.analyze(values)
}

///|
/// Synthesize a bandlimited spectrum on DH equiangular samples.
pub fn Spectrum::synthesize_dh(
  self : Spectrum,
  grid : DriscollHealyGrid,
) -> Result[Array[Double], HarmonicError] {
  if self.degree > grid.degree {
    return Err(InvalidInput("grid band limit is below spectrum degree"))
  }
  self.synthesize_rings(grid.rings(), grid.longitudes(), fn(ring) {
    grid_phase(ring, 4 * grid.n).0
  })
}
