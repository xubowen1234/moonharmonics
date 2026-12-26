///|
/// Versioned JSON with explicit normalization, phase and signed-order layout.
pub fn Spectrum::to_json(self : Spectrum) -> Json {
  Json::object({
    "format": Json::string("moonharmonics-real-v1"),
    "convention": Json::string("orthonormal-cs-l*l+l+m"),
    "degree": Json::number(self.degree.to_double()),
    "coefficients": Json::array(
      self.coefficients.map(fn(v) { Json::number(v) }),
    ),
  })
}

///|
pub fn Spectrum::to_json_string(self : Spectrum) -> String {
  self.to_json().stringify()
}

///|
/// Strict decoding: reject unknown/missing fields and convention mismatches.
/// When present, a number's original JSON token takes precedence over the
/// cached Double. Without it, only the supplied Double can be checked.
pub fn Spectrum::from_json(value : Json) -> Result[Spectrum, HarmonicError] {
  decode_spectrum_json(value, compacted=false)
}

///|
fn decode_spectrum_json(
  value : Json,
  compacted~ : Bool,
) -> Result[Spectrum, HarmonicError] {
  let object = match value {
    Object(o) => o
    _ => return Err(InvalidInput("spectrum must be a JSON object"))
  }
  if object.length() != 4 {
    return Err(InvalidInput("spectrum JSON needs exactly four fields"))
  }
  match object.get("format") {
    Some(String("moonharmonics-real-v1")) => ()
    _ => return Err(InvalidInput("unsupported spectrum format"))
  }
  match object.get("convention") {
    Some(String("orthonormal-cs-l*l+l+m")) => ()
    _ => return Err(InvalidInput("unsupported coefficient convention"))
  }
  let degree = match object.get("degree") {
    Some(Number(d, repr~)) => {
      let d = match repr {
        Some(token) => {
          guard spectrum_number(token, degree=true) is Some(number) else {
            return Err(InvalidInput("invalid JSON degree"))
          }
          number
        }
        None => d
      }
      if !finite(d) || d < 0.0 || d > MAX_DEGREE.to_double() || d.floor() != d {
        return Err(InvalidInput("invalid JSON degree"))
      }
      d.to_int()
    }
    _ => return Err(InvalidInput("JSON degree must be a number"))
  }
  let raw = match object.get("coefficients") {
    Some(Array(a)) => a
    _ => return Err(InvalidInput("JSON coefficients must be an array"))
  }
  let n = (degree + 1) * (degree + 1)
  if raw.length() != n {
    return Err(ShapeMismatch(n, raw.length()))
  }
  let coefficients = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    match raw[i] {
      Number(d, repr~) =>
        // Only the string entry point has already normalized long literals
        // before core converted them. A caller-supplied repr is authoritative.
        if !compacted && repr is Some(token) {
          guard spectrum_number(token) is Some(number) else {
            return Err(InvalidInput("invalid JSON coefficient"))
          }
          coefficients[i] = number
        } else {
          coefficients[i] = d
        }
      _ => return Err(InvalidInput("coefficient must be numeric"))
    }
  }
  Spectrum::new(degree, coefficients)
}

///|
/// Parse bounded input and reject duplicate keys rather than accepting ambiguous metadata.
pub fn Spectrum::from_json_string(
  text : String,
) -> Result[Spectrum, HarmonicError] {
  if text.length() > 2_000_000 {
    return Err(InvalidInput("spectrum JSON exceeds two million UTF-16 units"))
  }
  // Core 1.0 uses a stack-safe parser; its old depth argument no longer rejects
  // nesting. Preserve this format's input bound before constructing JSON trees.
  let long_numbers = []
  if !spectrum_json_depth_ok(text, long_numbers~) {
    return Err(InvalidInput("spectrum JSON exceeds eight nesting levels"))
  }
  // Avoid feeding unbounded mantissas to core, even for values that will
  // overflow. Keep the original text and core's fast path for ordinary JSON.
  let input = if long_numbers.is_empty() {
    text
  } else {
    let out = StringBuilder()
    let mut prev = 0
    for (start, end) in long_numbers {
      guard compact_spectrum_decimal(text[start:end]) is Some(number) else {
        return Err(InvalidInput("invalid spectrum JSON number"))
      }
      out.write_view(text[prev:start])
      out.write_string(number)
      prev = end
    }
    out.write_view(text[prev:])
    out.to_string()
  }
  let json = @json.parse(
    input,
    reject_duplicate_keys=true,
    preserve_number_repr=true,
  ) catch {
    _ => return Err(InvalidInput("invalid spectrum JSON"))
  }
  decode_spectrum_json(json, compacted=true)
}

///|
/// Convert from phase-free SN3D real harmonics in the same packed signed-order layout.
/// Input coefficients expand S_lm = (-1)^|m| sqrt(4pi/(2l+1)) R_lm.
/// This converts expansion coefficients, not sampled basis values.
pub fn Spectrum::from_sn3d(
  degree : Int32,
  coefficients : Array[Double],
) -> Result[Spectrum, HarmonicError] {
  Spectrum::from_convention(degree, coefficients, Schmidt, PhaseFree, Signed)
}

///|
/// Expansion coefficients for phase-free SN3D, with identical signed-order indexing.
pub fn Spectrum::to_sn3d(
  self : Spectrum,
) -> Result[Array[Double], HarmonicError] {
  self.to_convention(Schmidt, PhaseFree, Signed)
}

///|
// Collect oversized numeric runs during the existing depth scan. Only the
// strict decimal grammar below may authorize replacing a run, never a prefix.
fn spectrum_json_depth_ok(
  text : String,
  long_numbers~ : Array[(Int32, Int32)] = [],
) -> Bool {
  let mut depth = 0
  let mut quoted = false
  let mut escaped = false
  let mut i = 0
  while i < text.length() {
    let c = text[i]
    i += 1
    if quoted {
      if escaped {
        escaped = false
      } else if c == '\\' {
        escaped = true
      } else if c == '"' {
        quoted = false
      }
    } else if c == '"' {
      quoted = true
    } else if c is ('-' | '0'..<='9') {
      let start = i - 1
      while i < text.length() &&
            text[i] is ('0'..<='9' | '.' | '-' | '+' | 'e' | 'E') {
        i += 1
      }
      if i - start > SPECTRUM_DECIMAL_DIGITS {
        long_numbers.push((start, i))
      }
    } else if c == '{' || c == '[' {
      depth += 1
      if depth > 8 {
        return false
      }
    } else if c == '}' || c == ']' {
      depth -= 1
    }
  }
  // Syntax/shape, unmatched braces and unterminated strings are the parser's job.
  true
}

///|
// Every binary64 rounding midpoint needs at most 768 significant decimal
// digits (at worst a 54-bit integer times 5^1075). One extra sticky digit
// distinguishes an exact tie from a nonzero tail arbitrarily far beyond it.
const SPECTRUM_DECIMAL_DIGITS : Int32 = 768

///|
// Normalize the decimal point *before* conversion: core's fast path can cap
// the explicit exponent at 100000 before subtracting the fractional length.
// Keep nonzero underflow distinct from zero for the exact degree check.
fn compact_spectrum_decimal(
  token : StringView,
  degree~ : Bool = false,
) -> String? {
  let (sign, mantissa, exponent) = lexmatch token {
    (re"^-?" as sign) +
    (re"(0|[1-9][0-9]*)(\.[0-9]+)?" as mantissa) +
    (re"([eE][+\-]?[0-9]+)?" as exponent) +
    re"$" => (sign, mantissa, exponent)
    _ => return None
  }
  // A short coefficient needs only grammar validation and core conversion.
  if !degree && token.length() <= SPECTRUM_DECIMAL_DIGITS {
    return Some(token.to_owned())
  }
  // point counts places left of the decimal point relative to the first
  // nonzero digit. significant excludes trailing zeros, even past the prefix.
  let prefix = StringBuilder()
  let mut fractional = false
  let mut point = 0
  let mut digits = 0
  let mut significant = 0
  for c in mantissa {
    if c == '.' {
      fractional = true
      continue
    }
    if digits == 0 && c == '0' {
      if fractional {
        point -= 1
      }
      continue
    }
    if !fractional {
      point += 1
    }
    if digits < SPECTRUM_DECIMAL_DIGITS {
      prefix.write_char(c)
    }
    digits += 1
    if c != '0' {
      significant = digits
    }
  }
  if digits == 0 {
    return Some("\{sign}0")
  }
  // Only stop when even the entire mantissa cannot cancel the exponent.
  let limit = mantissa.length().to_int64() + 324L
  let mut shift = 0L
  for c in exponent {
    if c >= '0' && c <= '9' {
      shift = shift * 10L + (c.to_int() - '0').to_int64()
      if shift > limit {
        break
      }
    }
  }
  let point = if exponent is [_, '-', ..] {
    point.to_int64() - shift
  } else {
    point.to_int64() + shift
  }
  // A nonzero decimal is integral exactly when every significant digit
  // lies to the left of the point, independent of binary64 rounding.
  if point > 309L || (degree && point < significant.to_int64()) {
    return None
  }
  if point < -323L {
    // Preserve the sign and nonzero status until we know the field: this
    // rounds to signed zero as a coefficient but is never a valid degree.
    return Some("\{sign}1e-325")
  }
  let kept = if significant > SPECTRUM_DECIMAL_DIGITS {
    prefix.to_string() + "1"
  } else {
    prefix.to_string()[:significant].to_owned()
  }
  Some("\{sign}\{kept}e\{point.to_int() - kept.length()}")
}

///|
fn spectrum_number(token : String, degree~ : Bool = false) -> Double? {
  guard compact_spectrum_decimal(token, degree~) is Some(number) else {
    return None
  }
  let parsed = @json.parse(number) catch { _ => return None }
  match parsed {
    Number(d, ..) => Some(d)
    _ => None
  }
}
