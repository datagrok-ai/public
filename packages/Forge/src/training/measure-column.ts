import * as DG from 'datagrok-api/dg';

const MEASURE_WORDS: ReadonlySet<string> = new Set([
  // Anthropometrics
  'age', 'height', 'stature', 'weight', 'bodyweight', 'birthweight', 'bwt', 'mass', 'bmi', 'bsa', 'waist',
  'circumference', 'girth', 'ht', 'wt', 'heightbl', 'weightbl', 'bmibl',
  // Vital signs and ECG
  'sysbp', 'diabp', 'sbp', 'dbp', 'bp', 'systolic', 'diastolic', 'pulse', 'heartrate', 'resprate', 'temperature',
  'temp', 'spo2', 'oxysat', 'saturation', 'qtc', 'qtcf', 'qtcb', 'qrs',
  // Laboratory
  'glucose', 'gluc', 'cholesterol', 'chol', 'triglycerides', 'trig', 'hdl', 'ldl', 'hemoglobin', 'haemoglobin', 'hgb',
  'hba1c', 'hematocrit', 'hct', 'platelets', 'plat', 'plt', 'wbc', 'rbc', 'neutrophils', 'lymphocytes', 'monocytes',
  'eosinophils', 'creatinine', 'creat', 'bilirubin', 'bili', 'albumin', 'urea', 'sodium', 'potassium', 'chloride',
  'calcium', 'magnesium', 'phosphate', 'phos', 'ggt', 'ldh', 'crp', 'esr', 'tsh', 'insulin', 'ferritin', 'troponin',
  'psa', 'gfr', 'urate',
  // Pharmacology and chemistry
  'ic50', 'pic50', 'ec50', 'pec50', 'ki', 'cmax', 'tmax', 'clearance', 'halflife', 'solubility', 'permeability', 'papp',
  'clint', 'mw', 'molweight',
  // Molecular counts
  'hbd', 'hba',
  // Physical quantities
  'length', 'width', 'depth', 'thickness', 'diameter', 'radius', 'perimeter', 'area', 'volume', 'distance',
  'displacement', 'elevation', 'altitude', 'speed', 'velocity', 'acceleration', 'pressure', 'force', 'torque', 'power',
  'energy', 'horsepower', 'hp', 'rpm', 'density', 'viscosity', 'humidity', 'concentration', 'conc', 'absorbance',
  'wavelength', 'voltage', 'mileage', 'mpg',
  // Nutrition
  'calories', 'protein', 'fat', 'carbohydrates', 'carbs', 'fiber', 'fibre', 'sugar', 'sugars',
  // Money
  'price', 'cost', 'costs', 'income', 'salary', 'wage', 'wages', 'revenue', 'sales', 'profit', 'earnings', 'fare',
  'fee', 'fees', 'charges', 'payment', 'amount', 'budget', 'gdp', 'usd', 'eur', 'gbp', 'dollars', 'euros', '$', '€',
  '£',
  // Time spans
  'duration', 'dur', 'days', 'weeks', 'months', 'years', 'hours', 'minutes', 'seconds', 'yrs', 'hrs', 'mins', 'secs',
  'wks', 'los', 'trtdurd', 'durdis', 'lifespan', 'lifeexp', 'expectancy',
  // Other amounts
  'celsius', 'fahrenheit', 'kelvin', '%', 'percent', 'percentage', 'population',
]);

// Units: a whole candidate like a word, and the only suffixes a word may be glued to; µ is the micro sign U+00B5.
const MEASURE_UNITS: ReadonlySet<string> = new Set([
  'kg', 'mg', 'ug', 'µg', 'mcg', 'ng', 'lb', 'lbs', 'oz', 'cm', 'mm', 'km', 'um', 'µm', 'nm', 'ft', 'ml', 'dl', 'ul',
  'µl', 'mmol', 'umol', 'µmol', 'nmol', 'mmhg', 'kpa', 'psi', 'bpm', 'kcal', 'kj', 'mph', 'kph', 'kmh', 'hz', 'khz',
  'kw', 'kwh', 'mv', 'kda', 'degc', 'degf', 'pct',
]);

// Codes and exact units, matched only as written.
const MEASURE_CODES: ReadonlySet<string> = new Set([
  'HR', 'RR', 'MAP', 'ALT', 'AST', 'ALP', 'ALB', 'BUN', 'HB', 'IU', 'pM', 'mIU',
]);

// Two adjacent pieces of the name, in lower case.
const MEASURE_PHRASES: ReadonlySet<string> = new Set([
  'heart rate', 'respiratory rate', 'resp rate', 'viral load', 'half life', 'heavy atoms', 'rotatable bonds',
  'aromatic rings', 'survival time',
]);

// Grouping words: any of them in the name cancels a match.
const MEASURE_BLOCKERS: ReadonlySet<string> = new Set([
  'group', 'grp', 'gr', 'cat', 'category', 'categ', 'class', 'cls', 'level', 'lvl', 'grade', 'grd', 'stage', 'tier',
  'band', 'bin', 'bins', 'bucket', 'range', 'quartile', 'tertile', 'quintile', 'decile', 'decade', 'rank', 'rating',
  'code', 'cd', 'type', 'flag', 'fl', 'flg', 'ind', 'indicator', 'status', 'strength', 'spec', 'id', 'ids',
]);

const CHUNK = /[\p{L}\p{N}]+|[%$€£]/gu;
const LETTERS = /\p{L}+/gu;
const CASE_BORDER = /(?<=\p{Ll})(?=\p{Lu})|(?<=\p{Lu})(?=\p{Lu}\p{Ll})/u;

/** The measurement [column]'s name is (an entry of the English measure dictionary: a word, a unit, a code
 * written in capitals or a phrase), or undefined; a grouping word in the name (group, class, level, code, id, ...)
 * cancels it. Only the name is read. */
export function measureOf(column: DG.Column): string | undefined {
  const candidates: string[] = [];
  const atoms: string[] = [];
  for (const chunk of column.name.match(CHUNK) ?? []) {
    candidates.push(chunk);
    const glued = gluedWordOf(chunk.toLowerCase());
    if (glued !== undefined)
      candidates.push(glued);
    for (const piece of chunk.match(LETTERS) ?? []) {
      const parts = piece.split(CASE_BORDER);
      if (piece !== chunk)
        candidates.push(piece);
      if (parts.length > 1)
        candidates.push(...parts);
      atoms.push(...parts);
    }
  }
  if (candidates.some((c) => MEASURE_BLOCKERS.has(c.toLowerCase())))
    return undefined;
  const entry = candidates.find((c) => MEASURE_WORDS.has(c.toLowerCase()) || MEASURE_UNITS.has(c.toLowerCase()) ||
    MEASURE_CODES.has(c));
  if (entry !== undefined)
    return MEASURE_CODES.has(entry) ? entry : entry.toLowerCase();
  for (let i = 0; i + 1 < atoms.length; i++) {
    const phrase = `${atoms[i]} ${atoms[i + 1]}`.toLowerCase();
    if (MEASURE_PHRASES.has(phrase))
      return phrase;
  }
  return undefined;
}

/** The measure word [lower] is glued to a unit (`heightcm`: `height`), or undefined. */
function gluedWordOf(lower: string): string | undefined {
  for (const unit of MEASURE_UNITS) {
    if (lower.length > unit.length && lower.endsWith(unit) && MEASURE_WORDS.has(lower.slice(0, -unit.length)))
      return lower.slice(0, -unit.length);
  }
  return undefined;
}
