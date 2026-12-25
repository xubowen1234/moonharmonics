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
/// JSON callers cannot omit the phase tag or rely on an inferred coefficient shape.
pub fn Spectrum::from_json(value : Json) -> Result[Spectrum, HarmonicError] {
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
      if repr is Some(token) && !integral_degree_token(token, d) {
        return Err(InvalidInput("invalid JSON degree"))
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
      Number(d, ..) => coefficients[i] = d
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
  if !spectrum_json_depth_ok(text) {
    return Err(InvalidInput("spectrum JSON exceeds eight nesting levels"))
  }
  let json = @json.parse(
    text,
    reject_duplicate_keys=true,
    preserve_number_repr=true,
  ) catch {
    _ => return Err(InvalidInput("invalid spectrum JSON"))
  }
  Spectrum::from_json(json)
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
fn spectrum_json_depth_ok(text : String) -> Bool {
  let mut depth = 0
  let mut quoted = false
  let mut escaped = false
  for c in text.iter() {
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
/// A valid JSON decimal is integral iff its exponent cancels all fractional
/// places except trailing zeroes. Checking the rounded Double alone accepts
/// values immediately either side of an integer, including underflow to zero.
fn integral_degree_token(token : String, value : Double) -> Bool {
  let mut fractional = false
  let mut digits = 0
  let mut trailing = 0
  let mut nonzero = false
  let mut in_exponent = false
  let mut sign = 1
  let mut exponent = 0
  for c in token.iter() {
    if in_exponent {
      if c == '-' {
        sign = -1
      } else if c != '+' && exponent <= 2_000_000 {
        // Above the input length, additional digits cannot affect integrality.
        exponent = exponent * 10 + (c.to_int() - '0'.to_int())
      }
    } else if c == 'e' || c == 'E' {
      in_exponent = true
    } else if c == '.' {
      fractional = true
    } else if c != '-' {
      if fractional {
        digits += 1
      }
      if c == '0' {
        trailing += 1
      } else {
        nonzero = true
        trailing = 0
      }
    }
  }
  if !nonzero {
    value == 0.0
  } else {
    value > 0.0 && sign * exponent >= digits - trailing
  }
}
