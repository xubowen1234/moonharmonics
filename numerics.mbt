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
