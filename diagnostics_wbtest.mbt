///|
test "Parseval and energy statistics use the orthonormal convention" {
  let s = Spectrum::new(1, [(4.0 * @math.PI).sqrt(), 2.0, 3.0, 4.0]).unwrap()
  close(s.mean(), 1.0, 1.0e-15)
  close(s.energy().unwrap(), 4.0 * @math.PI + 29.0, 1.0e-14)
  close(s.gradient_energy().unwrap(), 58.0, 1.0e-14)
  let g = SphereGrid::new(1).unwrap()
  close(s.parseval_defect(g, s.synthesize(g).unwrap()).unwrap(), 0.0, 1.0e-14)
  close(s.distance(s).unwrap(), 0.0, 0.0)
  let huge = Spectrum::new(0, [1.0e200]).unwrap()
  close(
    huge.distance(Spectrum::zeros(0).unwrap()).unwrap() / 1.0e200,
    1.0,
    1.0e-15,
  )
  assert_true(rejected(huge.energy()))
}

///|
test "spectral RMS retains finite small and large norms independently of energy" {
  for scale in [1.0e-200, 1.0e200, 1.0e308] {
    let spectrum = Spectrum::new(1, [scale, -scale, scale, -scale]).unwrap()
    // Four orthonormal coefficients give sqrt(4*scale^2/(4*pi)).
    close(spectrum.rms().unwrap() / scale, 1.0 / @math.PI.sqrt(), 1.0e-13)
  }
  close(Spectrum::zeros(2).unwrap().rms().unwrap(), 0.0, 0.0)
}

///|
test "gradient energy ignores any finite constant offset" {
  for offset in [1.0e200, -1.0e308] {
    let shifted = Spectrum::new(1, [offset, 2.0, 3.0, 4.0]).unwrap()
    close(shifted.gradient_energy().unwrap(), 58.0, 1.0e-13)
    assert_true(rejected(shifted.energy()))
    close(
      Spectrum::new(0, [offset]).unwrap().gradient_energy().unwrap(),
      0.0,
      0.0,
    )
  }
}

///|
test "energy aggregates before rounding subnormal squares" {
  let tiny = @math.scalbn(1.0, -538)
  let unit = @math.scalbn(1.0, -1074)
  let field = Spectrum::new(1, Array::make(4, tiny)).unwrap()
  assert_true(unit > 0.0)
  assert_eq(field.band_power().unwrap()[1], unit)
  assert_eq(field.energy().unwrap(), unit)
  assert_eq(field.gradient_energy().unwrap(), 2.0 * unit)
}

///|
test "Parseval defect is finite for large matching and mismatching fields" {
  let grid = SphereGrid::new(0).unwrap()
  let small = Spectrum::new(0, [0.1 * (4.0 * @math.PI).sqrt()]).unwrap()
  close(small.parseval_defect(grid, [0.2]).unwrap(), 0.12 * @math.PI, 1.0e-14)
  assert_true(rejected(small.parseval_defect(grid, [1.0e250])))
  for amplitude in [1.0e155, 1.0e250] {
    let field = Spectrum::new(0, [amplitude * (4.0 * @math.PI).sqrt()]).unwrap()
    close(field.parseval_defect(grid, [amplitude]).unwrap(), 0.0, 1.0e-14)
    close(field.parseval_defect(grid, [2.0 * amplitude]).unwrap(), 3.0, 1.0e-14)
    assert_true(rejected(field.parseval_defect(grid, [0.0 / 0.0])))
  }
}
