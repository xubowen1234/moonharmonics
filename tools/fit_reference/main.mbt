///|
fn numbers(xs : Array[Double]) -> Json {
  Json::array(xs.map(fn(x) { Json::number(x) }))
}

///|
fn report(
  degree : Int32,
  ds : Array[@h.Direction],
  ys : Array[Double],
  ws : Array[Double],
) -> Unit {
  let fit = @h.fit_weighted(degree, ds, ys, ws).unwrap()
  println(
    Json::object({
      "degree": Json::number(degree.to_double()),
      "angles": Json::array(ds.map(fn(d) { numbers([d.theta(), d.phi()]) })),
      "values": numbers(ys),
      "weights": numbers(ws),
      "coefficients": numbers(fit.spectrum().values()),
      "rms": Json::number(fit.weighted_rms()),
      "rank": Json::number(fit.rank().to_double()),
    }).stringify(),
  )
}

///|
fn main {
  for degree in [0, 1, 2, 4] {
    let grid = @h.SphereGrid::new(degree + 2).unwrap()
    for variant = 0; variant < 8; variant = variant + 1 {
      let ds : Array[@h.Direction] = []
      let ys : Array[Double] = []
      let ws : Array[Double] = []
      let value_scale = if variant == 4 {
        1.0e-200
      } else if variant == 5 {
        1.0e200
      } else {
        1.0
      }
      let weight_scale = if variant == 2 {
        1.0e-300
      } else if variant == 3 {
        1.0e300
      } else if variant == 6 {
        1.0e-320
      } else {
        1.0
      }
      for i = 0; i < grid.size(); i = i + 1 {
        let d = grid.direction(i).unwrap()
        let (x, y, z) = d.cartesian()
        if variant != 0 && i % 4 == 0 {
          ds.push(d)
          ys.push(if i % 8 == 0 { 1.0e308 } else { -1.0e308 })
          ws.push(if i % 8 == 0 { 0.0 } else { -0.0 })
        }
        ds.push(d)
        ys.push(
          (2.0 + x - 3.0 * y + z + 0.01 * @math.sin(3.0 * i.to_double())) *
          value_scale,
        )
        let w = if variant == 7 {
          if i % 2 == 0 {
            1.0e-200
          } else {
            1.0e200
          }
        } else {
          (i % 7 + 1).to_double() * weight_scale
        }
        ws.push(w)
      }
      report(degree, ds, ys, ws)
    }
  }
  let d = @h.Direction::new(0.7, 0.2).unwrap()
  report(0, [d, d], [0.0, 1.0e308], [1.0e308, 1.0e-308])
  report(0, [d, d, d], [1.0e308, 1.0e308, -1.7e308], [1.0, 1.0, 1.0])
  report(0, [d, d], [-1.0e-200, 1.0e-200], [1.0, 1.0])
  for sign in [-1.0, 1.0] {
    report(0, [d, d, d], [sign * 1.0e308, -1.0e308, 0.0], [
      1.0e-308, 0.0, 1.0e308,
    ])
  }
  report(0, [d, d, d], [1.0e100, 3.0, -1.0e100], [1.0, 1.0, 1.0])
  report(0, [d, d, d], [0.1, 0.1, 0.1], [1.0, 1.0, 1.0])
  report(0, [d, d, d], [1.0, 1.0e308, 1.0000000000000002], [1.0, 0.0, 1.0])
}
