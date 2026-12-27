// abi-sauce sample viewer: canvas chromatogram, overview strip and selectable
// sequence text. Mounted with st.components.v2 (isolate_styles=False).
//
// Streamlit calls the default export on every rerun with the same parent
// element, so one Viewer lives per parent (WeakMap) and only redraws. Zoom and
// size preferences live at module level (the module is imported once per tab)
// and in localStorage, so they survive reruns, record changes and reloads.
// Nothing here calls setStateValue (that would rerun the script on every
// change). Python hears about three things only, as triggers: "trim" when a
// trim drag or base-menu trim ends, "history" for undo/redo, and "navigate"
// for previous/next sample.

const PREFS_KEY = "abi-sauce.trace-viewer.v1";
const DEFAULT_PREFS = Object.freeze({
  cellWidth: 14,
  gain: 1,
  baseColours: true,
  autoScale: true,
  textStyle: "quality",
  bottom: null,
  bottomOpen: true,
  bottomTab: "sequence",
});
const TEXT_STYLES = ["plain", "quality", "bases"];
// The viewer fills the window below its top, so the page itself doesn't scroll
// (app.py trims Streamlit's padding under the last element to match FILL_GAP).
// The trace takes the height left over; the bottom pane holds the sequence,
// the read's details and its flagged bases.
const FILL_GAP = 12;
const MIN_FILL_HEIGHT = 520;
const MIN_TRACE_HEIGHT = 200;
const MIN_BOTTOM_HEIGHT = 96;
const DEFAULT_BOTTOM_SHARE = 0.32;
const BOTTOM_TABS = ["sequence", "details", "flags", "edits"];
const MAX_FLAG_ROWS = 500;
// Auto-scale: the 85th-percentile called peak within LOCAL_WINDOW bases on
// each side fills AUTO_SCALE_FILL of the trace area. Quiet stretches are never
// magnified more than 1 / LOCAL_FLOOR times the whole-read scale, so noise in
// the trimmed ends doesn't blow up into fake peaks.
const LOCAL_WINDOW = 20;
const LOCAL_SMOOTHING = 10;
const LOCAL_PERCENTILE = 0.85;
const LOCAL_FLOOR = 0.2;
const AUTO_SCALE_FILL = 0.75;
const MIN_GAIN = 0.25;
const MAX_GAIN = 6;
const MIN_CELL = 1;
const MAX_CELL = 48;
const LETTER_MIN_CELL = 7;
const BASES_PER_GROUP = 10;
const HANDLE_HIT_PX = 7;
const OVERVIEW_EDGE_PX = 6;
const OVERVIEW_MIN_COLUMNS = 8;
const Q_LOW = 20;
const Q_MID = 30;
const MISSING_QUALITY = 255;
const TOAST_MS = 7000;

const LAYOUT = Object.freeze({
  rulerBaseline: 12,
  letterCenter: 27,
  flagTop: 37,
  traceTop: 48,
  qualityHeight: 16,
  qualityGap: 8,
  bottomPad: 4,
});
const OVERVIEW = Object.freeze({
  traceTop: 4,
  traceHeight: 32,
  qualityHeight: 14,
});

const LIGHT_TRACE = {
  A: "#008000",
  C: "#0000ff",
  G: "#000000",
  T: "#ff0000",
  N: "#ff00ff",
};
const DARK_TRACE = {
  A: "#22c55e",
  C: "#3b82f6",
  G: "#e5e7eb",
  T: "#ef4444",
  N: "#f472b6",
};
const FLAG_COLOUR = "#f59e0b";
// A call you removed: a red line where it was.
const REMOVED_COLOUR = "#ef4444";
// The letters a call can be: the four bases, the IUPAC codes, and N.
const CALL_LETTERS = "ACGTRYKMSWBDHVN";
const IUPAC_PAIRS = { AG: "R", CT: "Y", GT: "K", AC: "M", CG: "S", AT: "W" };

// IUPAC codes a search may use, as the set of bases each one stands for.
const IUPAC = {
  A: "A",
  C: "C",
  G: "G",
  T: "T",
  U: "T",
  R: "AG",
  Y: "CT",
  S: "CG",
  W: "AT",
  K: "GT",
  M: "AC",
  B: "CGT",
  D: "AGT",
  H: "ACT",
  V: "ACG",
  N: "ACGT",
};
const COMPLEMENT = {
  A: "T",
  C: "G",
  G: "C",
  T: "A",
  U: "A",
  R: "Y",
  Y: "R",
  S: "S",
  W: "W",
  K: "M",
  M: "K",
  B: "V",
  D: "H",
  H: "D",
  V: "B",
  N: "N",
};

const clamp = (value, lo, hi) => Math.max(lo, Math.min(hi, value));
const reverseComplement = (text) =>
  [...text]
    .reverse()
    .map((letter) => COMPLEMENT[letter] || "N")
    .join("");
// While selecting in the sequence text, its pane scrolls once the pointer is
// this close (px) to its top or bottom edge, or past it: no closer than the
// pane's padding, so selecting on its first or last line doesn't scroll it.
const AUTOSCROLL_EDGE = 5;
// A Mac's Control-click is a right-click.
const IS_MAC = /Mac|iPhone|iPad/.test(
  navigator.platform || navigator.userAgent || "",
);
// So the call editor's click is Command-click on a Mac, Ctrl-click elsewhere.
const EDIT_KEY = IS_MAC ? "⌘" : "Ctrl";
function isEditClick(event) {
  return IS_MAC ? event.metaKey : event.ctrlKey;
}

function iupacFor(a, b) {
  return IUPAC_PAIRS[[a, b].sort().join("")] || null;
}

// A Find query that is a base number ("250", "1,250") or a range ("200-300",
// "200–300", "200..300", "200 to 300"): [first, last] as typed, else null.
function parseGoTo(text) {
  const match = /^(\d[\d,]*)(?:\s*(?:-|–|—|\.\.|to)\s*(\d[\d,]*))?$/i.exec(
    text.trim(),
  );
  if (!match) return null;
  const first = Number(match[1].replaceAll(",", ""));
  const last = match[2] ? Number(match[2].replaceAll(",", "")) : first;
  return Number.isSafeInteger(first) && Number.isSafeInteger(last)
    ? [first, last]
    : null;
}

// A range typed as far as its first number and the dash ("200-", "200 to").
const partialGoTo = (text) =>
  /^\d[\d,]*\s*(?:-|–|—|\.{1,2}|to?)\s*$/i.test(text.trim());

const prefs = loadPrefs();
const viewByRead = new Map();
// Focus requests already applied (a read opened from an alignment), so that a
// later rerun or remount does not move the view back.
const appliedFocus = new Set();
const viewers = new WeakMap();

function loadPrefs() {
  try {
    const raw = window.localStorage.getItem(PREFS_KEY);
    if (raw) {
      const stored = JSON.parse(raw);
      return {
        cellWidth: clamp(
          Number(stored.cellWidth) || DEFAULT_PREFS.cellWidth,
          MIN_CELL,
          MAX_CELL,
        ),
        gain: clamp(
          Number(stored.gain) || DEFAULT_PREFS.gain,
          MIN_GAIN,
          MAX_GAIN,
        ),
        baseColours: stored.baseColours !== false,
        autoScale: stored.autoScale !== false,
        textStyle: TEXT_STYLES.includes(stored.textStyle)
          ? stored.textStyle
          : DEFAULT_PREFS.textStyle,
        bottom: Number(stored.bottom) > 0 ? Number(stored.bottom) : null,
        bottomOpen: stored.bottomOpen !== false,
        bottomTab: BOTTOM_TABS.includes(stored.bottomTab)
          ? stored.bottomTab
          : DEFAULT_PREFS.bottomTab,
      };
    }
  } catch (_error) {
    // Storage can be unavailable (private mode, sandboxing); defaults are fine.
  }
  return { ...DEFAULT_PREFS };
}

function savePrefs() {
  try {
    window.localStorage.setItem(PREFS_KEY, JSON.stringify(prefs));
  } catch (_error) {
    // Ignore: preferences then last for this tab only.
  }
}

// Arrays arrive as little-endian base64 (every browser platform is little-endian).
function decode(field) {
  const binary = atob(field.b64);
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i += 1) bytes[i] = binary.charCodeAt(i);
  switch (field.dtype) {
    case "i2":
      return new Int16Array(bytes.buffer);
    case "i4":
      return new Int32Array(bytes.buffer);
    case "u1":
      return bytes;
    case "f4":
      return new Float32Array(bytes.buffer);
    default:
      throw new Error(`abi-sauce trace viewer: unknown dtype ${field.dtype}`);
  }
}

function buildRead(data) {
  const n = data.bases.length;
  const channels = data.channels.map((channel) => ({
    base: channel.base,
    signal: decode(channel),
  }));
  const read = {
    key: `${data.record}\u0000${data.orientation}`,
    record: data.record,
    name: data.name || data.record,
    run: data.run || {},
    orientation: data.orientation,
    n,
    bases: data.bases,
    channels,
    baseIndex: decode(data.base_index),
    peak: decode(data.peak),
    left: decode(data.span_left),
    right: decode(data.span_right),
    quality: decode(data.quality),
    secondRatio: data.second_ratio
      ? decode(data.second_ratio)
      : new Uint8Array(n),
    secondBase: data.second_base || " ".repeat(n),
    mixed: data.mixed ? decode(data.mixed) : new Uint8Array(n),
    qc: data.qc || { flags: [], mixed_min_count: 10, mixed_min_fraction: 0.02 },
    sequenceLength: data.sequence_length,
    trim: data.trim,
    signalScale: 1,
    localScale: null,
    columnMax: null,
  };
  const heights = calledPeakHeights(read);
  read.signalScale = robustSignalScale(read, heights);
  read.localScale = localSignalScale(heights, read.signalScale);
  read.columnMax = columnMaxima(read);
  read.hasQuality = !read.qc.flags.some((flag) => flag.kind === "no_quality");
  read.edits = buildEdits(data.edits, read);
  return read;
}

// The read's call edits, by column: which calls you changed or added (and
// what each was), and where the calls you removed were.
function buildEdits(edits, read) {
  const byCol = new Map();
  for (const [
    index,
    kind,
    was,
    wasQuality,
    wasRatio,
    wasSecond,
  ] of edits?.calls || []) {
    const col = columnForIndex(read, index);
    if (col < read.n && read.baseIndex[col] === index)
      byCol.set(col, { kind, was, wasQuality, wasRatio, wasSecond });
  }
  const removed = (edits?.removed || []).map(
    ([position, base, quality, source, ratio, second]) => ({
      position,
      base,
      quality,
      source,
      ratio,
      second,
      col: columnForSample(read, position),
      // The call it sat before, in the text (read.n: after the last call).
      before: columnAfterSample(read, position),
    }),
  );
  const stops = new Set(byCol.keys());
  for (const mark of removed) stops.add(Math.min(mark.col, read.n - 1));
  return {
    editable: Boolean(edits?.editable),
    count: Number(edits?.count) || 0,
    checkedQuality: edits?.checked_quality ?? 40,
    byCol,
    removed,
    cols: [...stops].sort((a, b) => a - b),
  };
}

// The column whose span holds trace sample s (columns are in trace order).
function columnForSample(read, sample) {
  let lo = 0;
  let hi = read.n - 1;
  let found = 0;
  while (lo <= hi) {
    const mid = (lo + hi) >> 1;
    if (read.left[mid] <= sample) {
      found = mid;
      lo = mid + 1;
    } else hi = mid - 1;
  }
  return found;
}

// The first column whose peak comes after trace sample s.
function columnAfterSample(read, sample) {
  let lo = 0;
  let hi = read.n;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (read.peak[mid] <= sample) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

function traceLengthOf(read) {
  return Math.min(...read.channels.map((channel) => channel.signal.length));
}

// The four channels at one trace sample, tallest first.
function channelsAt(read, position) {
  return read.channels
    .map((channel) => ({
      base: channel.base,
      height: channel.signal[position] || 0,
    }))
    .sort((a, b) => b.height - a.height);
}

// The tallest local maximum of any channel in samples [from, to], or null.
function localPeak(read, from, to) {
  let best = null;
  for (const channel of read.channels) {
    const signal = channel.signal;
    const lo = Math.max(1, Math.ceil(from));
    const hi = Math.min(signal.length - 2, Math.floor(to));
    for (let s = lo; s <= hi; s += 1) {
      const value = signal[s];
      if (value >= signal[s - 1] && value > signal[s + 1])
        if (!best || value > best.height)
          best = { position: s, base: channel.base, height: value };
    }
  }
  return best;
}

// Height of each column's called peak (tallest channel for N and other codes).
function calledPeakHeights(read) {
  const heights = new Float32Array(read.n);
  const byBase = new Map(
    read.channels.map((channel) => [channel.base, channel.signal]),
  );
  for (let col = 0; col < read.n; col += 1) {
    const position = read.peak[col];
    const own = byBase.get(read.bases[col]);
    let height = own ? own[position] : 0;
    if (!own)
      for (const channel of read.channels)
        height = Math.max(height, channel.signal[position]);
    heights[col] = height || 0;
  }
  return heights;
}

// Whole-read scale: the tall end of the called peaks inside the kept region
// rather than the absolute maximum, so dye blobs at the start don't flatten it.
function robustSignalScale(read, peakHeights) {
  const heights = [];
  for (let col = 0; col < read.n; col += 1) {
    const index = read.baseIndex[col];
    if (index < read.trim.keep_start || index >= read.trim.keep_end) continue;
    heights.push(peakHeights[col]);
  }
  if (heights.length < 10) {
    let max = 1;
    for (const channel of read.channels)
      for (const value of channel.signal) if (value > max) max = value;
    return max;
  }
  heights.sort((a, b) => a - b);
  return Math.max(1, heights[Math.floor(heights.length * 0.97)] * 1.08);
}

// Per-column reference height for auto-scale: a rolling high percentile of
// nearby called peaks, floored and smoothed so the scale drifts gently.
function localSignalScale(peakHeights, wholeReadScale) {
  const n = peakHeights.length;
  const floor = Math.max(1, wholeReadScale * LOCAL_FLOOR);
  const raw = new Float32Array(n);
  const nearby = [];
  for (let col = 0; col < n; col += 1) {
    nearby.length = 0;
    const lo = Math.max(0, col - LOCAL_WINDOW);
    const hi = Math.min(n - 1, col + LOCAL_WINDOW);
    for (let k = lo; k <= hi; k += 1) nearby.push(peakHeights[k]);
    nearby.sort((a, b) => a - b);
    const level = nearby[Math.floor((nearby.length - 1) * LOCAL_PERCENTILE)];
    raw[col] = Math.max(floor, level);
  }
  const smoothed = new Float32Array(n);
  let sum = 0;
  let count = 0;
  for (let col = 0; col < Math.min(n, LOCAL_SMOOTHING); col += 1) {
    sum += raw[col];
    count += 1;
  }
  for (let col = 0; col < n; col += 1) {
    const add = col + LOCAL_SMOOTHING;
    const drop = col - LOCAL_SMOOTHING - 1;
    if (add < n) {
      sum += raw[add];
      count += 1;
    }
    if (drop >= 0) {
      sum -= raw[drop];
      count -= 1;
    }
    smoothed[col] = sum / count;
  }
  return smoothed;
}

// Tallest sample of each channel within each base's span, for the overview.
function columnMaxima(read) {
  return read.channels.map((channel) => {
    const signal = channel.signal;
    const maxima = new Float32Array(read.n);
    for (let col = 0; col < read.n; col += 1) {
      const a = Math.max(0, Math.ceil(read.left[col]));
      const b = Math.min(signal.length - 1, Math.floor(read.right[col]));
      let tallest = 0;
      for (let s = a; s <= b; s += 1)
        if (signal[s] > tallest) tallest = signal[s];
      maxima[col] = tallest;
    }
    return { base: channel.base, maxima };
  });
}

// First column whose base index is >= index (columns are in increasing order).
// 1234 → "1,234".
const fmtCount = (value) => Number(value).toLocaleString("en-US");

function columnForIndex(read, index) {
  let lo = 0;
  let hi = read.n;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (read.baseIndex[mid] < index) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

function indexForColumn(read, col) {
  return col >= read.n ? read.sequenceLength : read.baseIndex[col];
}

function parseColor(value) {
  const match = /rgba?\(([^)]+)\)/.exec(value || "");
  if (!match) return null;
  const parts = match[1]
    .split(/[\s,/]+/)
    .filter(Boolean)
    .map(Number);
  return {
    r: parts[0],
    g: parts[1],
    b: parts[2],
    a: parts.length > 3 ? parts[3] : 1,
  };
}

function relativeLuminance({ r, g, b }) {
  return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
}

// Matches of a base query on either strand of `bases`, as [first, last] columns.
function findMatches(bases, rawQuery) {
  const query = rawQuery.toUpperCase().replace(/[^A-Z]/g, "");
  if (query.length < 2 || [...query].some((letter) => !IUPAC[letter])) {
    return { query, hits: [], valid: query.length < 2 };
  }
  const pattern = (text) =>
    [...text]
      .map((letter) =>
        IUPAC[letter].length === 1 ? IUPAC[letter] : `[${IUPAC[letter]}]`,
      )
      .join("");
  const reverse = [...query]
    .reverse()
    .map((letter) => COMPLEMENT[letter])
    .join("");
  const found = new Map();
  for (const text of reverse === query ? [query] : [query, reverse]) {
    const matcher = new RegExp(`(?=(${pattern(text)}))`, "g");
    let match = matcher.exec(bases);
    while (match) {
      found.set(match.index, [match.index, match.index + query.length - 1]);
      matcher.lastIndex = match.index + 1;
      match = matcher.exec(bases);
    }
  }
  const hits = [...found.values()].sort((a, b) => a[0] - b[0]);
  return { query, hits, valid: true };
}

async function copyText(text) {
  try {
    if (navigator.clipboard && window.isSecureContext) {
      await navigator.clipboard.writeText(text);
      return true;
    }
  } catch (_error) {
    // Fall through to the selection-based copy.
  }
  const area = document.createElement("textarea");
  area.value = text;
  area.setAttribute("readonly", "");
  area.style.cssText = "position:fixed;top:0;left:0;opacity:0";
  document.body.appendChild(area);
  area.select();
  let copied = false;
  try {
    copied = document.execCommand("copy");
  } catch (_error) {
    copied = false;
  }
  area.remove();
  return copied;
}

const SHORTCUTS = [
  ["Drag the trace", "Pan along the read"],
  ["Ctrl or Alt + scroll", "Zoom in and out"],
  ["Drag the corner", "Stretch the trace taller or wider"],
  ["Drag a dashed line", "Move a trim edge"],
  ["Right-click a base", "Trim or copy from that base"],
  ["Right-click the selection", "Copy it or keep only those bases"],
  [`${EDIT_KEY} + click a base`, "Change or remove its call"],
  [
    `${EDIT_KEY} + click beside a call`,
    "Add a call there, at the peak if there is one",
  ],
  ["Enter, with one base selected", "Change or remove its call"],
  ["A letter in the call editor", "Set the call; Delete removes it"],
  ["Add a call before or after, in the call editor", "Put a call between two"],
  ["E, Shift + E", "Next or previous edited call"],
  ["Click, Shift-click", "Select bases, in the trace or the text"],
  ["Drag in the text", "Select bases"],
  ["Shift + right-click", "The browser's own menu"],
  ["← →, with Shift", "Move or extend the selection"],
  ["Ctrl/Cmd + C", "Copy the selected bases"],
  ["F, Shift + F", "Next or previous flagged base"],
  ["/", "Find bases, or go to a base"],
  ["250, 200-300 in Find", "Go to base 250, or select bases 200–300"],
  ["Enter, Shift + Enter", "Next or previous match (in Find)"],
  ["[ and ]", "Previous or next sample"],
  ["Home, End", "Jump to the start or end of the kept region"],
  ["Ctrl/Cmd + Z", "Undo the last trim change or call edit (Shift to redo)"],
  ["Esc", "Clear the selection or close a menu"],
];

const TEMPLATE = `
  <div class="abi-tv-toolbar">
    <input type="search" class="abi-tv-find" placeholder="Find bases or go to, e.g. GAATTC or 250" aria-label="Find bases, or go to a base" title="Bases (IUPAC letters) are found on both strands. A number goes to that base; a range such as 200-300 selects it. Enter goes to the next match." spellcheck="false" autocomplete="off">
    <span class="abi-tv-find-count" role="status"></span>
    <label class="abi-tv-ctl"><input type="checkbox" class="abi-tv-basecol">Base colours</label>
    <label class="abi-tv-ctl abi-tv-orient" title="Show this read as its reverse complement. It is saved with the read, so exports, BLAST and alignments use it too." hidden><input type="checkbox" role="switch" class="abi-tv-switch abi-tv-rc">Reverse-complement</label>
    <span class="abi-tv-spacer"></span>
    <button type="button" class="abi-tv-btn abi-tv-export-btn" title="Save what the trace shows as a picture: PNG for slides and notes, SVG to edit for a figure">Export view</button>
    <button type="button" class="abi-tv-btn abi-tv-shortcuts-btn" aria-expanded="false">Shortcuts</button>
  </div>
  <div class="abi-tv-shortcuts" hidden></div>
  <div class="abi-tv-trace">
    <div class="abi-tv-stage">
      <canvas class="abi-tv-canvas" tabindex="0" aria-label="Chromatogram trace. Arrow keys move the selection; Shift extends it; right-click a base for trim and copy actions."></canvas>
      <div class="abi-tv-tip" role="status"></div>
      <div class="abi-tv-grip" title="Drag right for wider bases. Double-click to reset."></div>
    </div>
    <div class="abi-tv-rail" title="Peak height. Scroll to change, double-click to reset.">
      <button type="button" class="abi-tv-auto" title="Auto-scale: fit peaks to the signal around them, so they stay readable as the read fades. Off: one scale for the whole read.">Auto</button>
      <input type="range" class="abi-tv-gain" min="${Math.log2(MIN_GAIN)}" max="${Math.log2(MAX_GAIN).toFixed(2)}" step="0.02" aria-label="Peak height" aria-orientation="vertical">
      <span class="abi-tv-gain-out"></span>
    </div>
  </div>
  <div class="abi-tv-overview-row">
    <div class="abi-tv-overview">
      <canvas class="abi-tv-overview-canvas" aria-label="Overview of the whole read. Drag the box to move, its edges to zoom."></canvas>
    </div>
    <button type="button" class="abi-tv-btn abi-tv-narrower" title="Narrower (Ctrl or Alt + scroll)" aria-label="Narrower">−</button>
    <button type="button" class="abi-tv-btn abi-tv-wider" title="Wider (Ctrl or Alt + scroll)" aria-label="Wider">+</button>
    <button type="button" class="abi-tv-btn abi-tv-fit" title="Fit the whole read in view">Fit read</button>
  </div>
  <div class="abi-tv-status">
    <div class="abi-tv-toast" role="status" hidden></div>
    <span class="abi-tv-flags"></span>
    <button type="button" class="abi-tv-btn abi-tv-next-flag" title="Jump to the next flagged base (F)" hidden>Next flag</button>
    <span class="abi-tv-sel"></span>
    <span class="abi-tv-spacer"></span>
    <span class="abi-tv-keep"></span>
    <button type="button" class="abi-tv-btn abi-tv-undo" title="Undo the last trim change or call edit (Ctrl/Cmd + Z)" hidden>Undo</button>
  </div>
  <div class="abi-tv-divider" role="separator" aria-orientation="horizontal" tabindex="0" aria-label="Resize the bottom pane" title="Drag to resize the bottom pane. Double-click to hide or show it."><i></i></div>
  <div class="abi-tv-bottom">
    <div class="abi-tv-tabs" role="tablist" aria-label="About this read">
      <button type="button" role="tab" class="abi-tv-tab" data-tab="sequence">Sequence</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="details">Read details</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="flags">Flagged bases</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="edits" hidden>Edits</button>
      <span class="abi-tv-spacer"></span>
      <span class="abi-tv-seqtools">
        <span class="abi-tv-seg" role="group" aria-label="Sequence text colouring">
          <button type="button" data-style="plain" title="One text colour">Plain</button>
          <button type="button" data-style="quality" title="Underline bases under Q${Q_MID}">Quality</button>
          <button type="button" data-style="bases" title="Colour every base">Bases</button>
        </span>
        <button type="button" class="abi-tv-btn abi-tv-copy-kept">Copy kept sequence</button>
        <button type="button" class="abi-tv-btn abi-tv-copy-fasta">Copy FASTA</button>
      </span>
      <button type="button" class="abi-tv-btn abi-tv-collapse" aria-expanded="true"></button>
    </div>
    <div class="abi-tv-panel" data-panel="sequence" role="tabpanel">
      <div class="abi-tv-seq" aria-label="Called bases"></div>
      <div class="abi-tv-legend">
        <span class="abi-tv-legend-mixed"><span class="abi-tv-sample abi-tv-mixed">ACG</span>mixed peak (second peak at least <span class="abi-tv-mixed-pct">35</span>% of the main one)</span>
        <span class="abi-tv-legend-quality"><span class="abi-tv-sample abi-tv-q-lo">ACG</span>Q under ${Q_LOW}</span>
        <span class="abi-tv-legend-quality"><span class="abi-tv-sample abi-tv-q-mid">ACG</span>Q ${Q_LOW}–${Q_MID - 1}</span>
        <span><span class="abi-tv-sample abi-tv-cut">ACGT</span>trimmed</span>
        <span class="abi-tv-legend-edits" hidden><span class="abi-tv-sample abi-tv-edited">A</span>a call you changed or added, <span class="abi-tv-sample abi-tv-removed-before">C</span>where you removed one</span>
        <span><span class="abi-tv-sw abi-tv-sw-hatch"></span>removed by quality trimming (fixed trims apply inside it)</span>
      </div>
    </div>
    <div class="abi-tv-panel" data-panel="details" role="tabpanel" hidden><dl class="abi-tv-details"></dl></div>
    <div class="abi-tv-panel" data-panel="flags" role="tabpanel" hidden><div class="abi-tv-flaglist"></div></div>
    <div class="abi-tv-panel" data-panel="edits" role="tabpanel" hidden><div class="abi-tv-editlist"></div></div>
  </div>
  <div class="abi-tv-menu" role="menu" tabindex="-1" hidden></div>
  <span class="abi-tv-probe"></span>
`;

class Viewer {
  constructor(parent) {
    this.root = document.createElement("div");
    this.root.className = "abi-tv abi-tv-fill";
    this.root.innerHTML = TEMPLATE;
    parent.appendChild(this.root);

    const $ = (selector) => this.root.querySelector(selector);
    this.traceEl = $(".abi-tv-trace");
    this.canvas = $(".abi-tv-canvas");
    this.ctx = this.canvas.getContext("2d");
    this.overview = $(".abi-tv-overview-canvas");
    this.octx = this.overview.getContext("2d");
    this.tip = $(".abi-tv-tip");
    this.toast = $(".abi-tv-toast");
    this.grip = $(".abi-tv-grip");
    this.rail = $(".abi-tv-rail");
    this.menu = $(".abi-tv-menu");
    this.seqEl = $(".abi-tv-seq");
    this.seqPanel = $('.abi-tv-panel[data-panel="sequence"]');
    this.textDrag = null;
    this.textScrollFrame = 0;
    this.goTarget = null;
    this.flagsEl = $(".abi-tv-flags");
    this.nextFlagBtn = $(".abi-tv-next-flag");
    this.selEl = $(".abi-tv-sel");
    this.keepEl = $(".abi-tv-keep");
    this.undoBtn = $(".abi-tv-undo");
    this.copyKeptBtn = $(".abi-tv-copy-kept");
    this.copyFastaBtn = $(".abi-tv-copy-fasta");
    this.gainInput = $(".abi-tv-gain");
    this.gainOut = $(".abi-tv-gain-out");
    this.autoBtn = $(".abi-tv-auto");
    this.baseColInput = $(".abi-tv-basecol");
    this.orientEl = $(".abi-tv-orient");
    this.rcInput = $(".abi-tv-rc");
    this.findInput = $(".abi-tv-find");
    this.findCount = $(".abi-tv-find-count");
    this.shortcutsBtn = $(".abi-tv-shortcuts-btn");
    this.exportBtn = $(".abi-tv-export-btn");
    this.exportPanel = null;
    this.shortcutsEl = $(".abi-tv-shortcuts");
    this.styleButtons = [...this.root.querySelectorAll(".abi-tv-seg button")];
    this.probe = $(".abi-tv-probe");
    this.toolbarEl = $(".abi-tv-toolbar");
    this.overviewRowEl = $(".abi-tv-overview-row");
    this.statusEl = $(".abi-tv-status");
    this.dividerEl = $(".abi-tv-divider");
    this.bottomEl = $(".abi-tv-bottom");
    this.collapseBtn = $(".abi-tv-collapse");
    this.tabButtons = [...this.root.querySelectorAll(".abi-tv-tab")];
    this.flagsTab = $('.abi-tv-tab[data-tab="flags"]');
    this.editsTab = $('.abi-tv-tab[data-tab="edits"]');
    this.panels = [...this.root.querySelectorAll(".abi-tv-panel")];
    this.seqToolsEl = $(".abi-tv-seqtools");
    this.detailsEl = $(".abi-tv-details");
    this.flagListEl = $(".abi-tv-flaglist");
    this.editListEl = $(".abi-tv-editlist");

    this.read = null;
    this.setTrigger = null;
    this.ui = { can_undo: false, can_redo: false };
    this.scrollX = 0;
    this.sel = null;
    this.selAnchor = null;
    this.hover = -1;
    this.drag = null;
    this.gripDrag = null;
    this.dividerDrag = null;
    this.fillHeight = 0;
    this.overviewDrag = null;
    this.keep = null;
    this.pending = false;
    this.pendingTimer = 0;
    this.pendingLabel = null;
    // The call editor while it is open, and the call edit awaiting a rerun.
    this.editor = null;
    this.editFocus = null;
    this.callPending = false;
    this.textEdit = null;
    this.toastTimer = 0;
    this.spans = [];
    this.perLine = 0;
    this.palette = null;
    this.frame = 0;
    this.lastWidth = 0;
    this.listeners = [];
    this.signature = null;
    this.hits = [];
    this.hitIndex = -1;
    this.flagCols = [];
    this.mixedKept = 0;
    this.mixedFlagged = false;

    this.buildShortcuts();
    this.applyPrefsToControls();
    this.bindEvents();
  }

  listen(target, type, handler, options) {
    target.addEventListener(type, handler, options);
    this.listeners.push(() =>
      target.removeEventListener(type, handler, options),
    );
  }

  destroy() {
    this.exportPanel?.close();
    cancelAnimationFrame(this.frame);
    clearTimeout(this.pendingTimer);
    clearTimeout(this.toastTimer);
    this.resizeObserver?.disconnect();
    for (const remove of this.listeners) remove();
    this.listeners = [];
    this.root.remove();
  }

  buildShortcuts() {
    const list = document.createElement("dl");
    for (const [keys, action] of SHORTCUTS) {
      const term = document.createElement("dt");
      term.textContent = keys;
      const description = document.createElement("dd");
      description.textContent = action;
      list.append(term, description);
    }
    this.shortcutsEl.appendChild(list);
  }

  // ---- data -------------------------------------------------------------

  update(data, setTrigger) {
    this.setTrigger = setTrigger;
    this.palette = this.resolvePalette();
    this.applyPalette();
    if (!data || !data.bases) return;
    this.ui = data.ui || { can_undo: false, can_redo: false };
    // The switch shows the read as Python has it, so a request that changed
    // nothing (or failed) puts it back.
    this.orientEl.hidden = !this.ui.can_orient;
    this.rcInput.checked = data.orientation === "reverse_complement";
    this.rcInput.disabled = false;

    const signature = [
      data.record,
      data.orientation,
      data.bases,
      JSON.stringify(data.trim),
      JSON.stringify(data.edits || null),
      ...data.channels.map((channel) => channel.b64.length),
    ].join("\u0000");
    if (signature === this.signature) {
      // Same read and trim (for example a rerun caused by another widget, or a
      // trim request that Python left unchanged): just drop any pending change.
      if (this.pending) this.resetKeep();
      if (this.callPending) {
        this.callPending = false;
        this.pendingLabel = null;
        this.editFocus = null;
      }
      this.updateStatus();
      this.fitToWindow();
      this.requestDraw();
      this.applyFocus(data.focus, data.record);
      return;
    }
    this.signature = signature;

    const previousKey = this.read?.key;
    const announce = this.pendingLabel;
    const editFocus = this.editFocus;
    this.callPending = false;
    this.editFocus = null;
    this.saveView();
    this.read = buildRead(data);
    this.keep = {
      start: this.read.trim.keep_start,
      end: this.read.trim.keep_end,
    };
    this.pending = false;
    this.pendingLabel = null;
    clearTimeout(this.pendingTimer);
    this.closeMenu();

    const sameRead = previousKey === this.read.key;
    // An export of another read (or the other way round) would be stale.
    if (!sameRead) this.exportPanel?.close();
    if (!sameRead) {
      this.sel = null;
      this.hover = -1;
      this.restoreView();
      this.perLine = 0;
      this.hideToast();
    }
    this.root.querySelector(".abi-tv-mixed-pct").textContent = String(
      this.read.qc.mixed_ratio_percent ?? 35,
    );
    this.computeFlags();
    this.runFind(false);
    if (sameRead) this.keepEditInPlace(editFocus);
    this.renderSequence(true);
    this.updateStatus();
    this.fitToWindow();
    requestAnimationFrame(() => this.fitToWindow());
    this.requestDraw();
    if (sameRead && announce) this.showToast(announce);
    this.applyFocus(data.focus, data.record);
  }

  // Select and centre one base, once per request: a read opened at a base
  // from the alignment viewer. focus.base is a display base index.
  applyFocus(focus, record) {
    const read = this.read;
    if (!focus || !read || focus.record !== record) return;
    const key = `${record}\u0000${focus.nonce}`;
    const base = Number(focus.base);
    if (appliedFocus.has(key) || !Number.isInteger(base)) return;
    appliedFocus.add(key);
    const col = clamp(columnForIndex(read, base), 0, read.n - 1);
    const place = () => {
      if (this.read !== read) return;
      const width = this.canvas.clientWidth || 600;
      this.scrollX = Math.max(0, (col + 0.5) * prefs.cellWidth - width / 2);
      this.selectColumns(col, col, false);
    };
    place();
    // On a first mount the canvas may not have its width yet.
    requestAnimationFrame(place);
  }

  resetKeep() {
    clearTimeout(this.pendingTimer);
    this.pending = false;
    this.pendingLabel = null;
    this.keep = {
      start: this.read.trim.keep_start,
      end: this.read.trim.keep_end,
    };
    this.computeFlags();
    this.styleSequence();
    this.updateStatus();
    this.requestDraw();
  }

  saveView() {
    const read = this.read;
    if (!read) return;
    const width = this.canvas.clientWidth || 1;
    viewByRead.set(read.key, (this.scrollX + width / 2) / prefs.cellWidth);
  }

  restoreView() {
    const read = this.read;
    const width = this.canvas.clientWidth || 600;
    const centre = viewByRead.get(read.key);
    if (centre !== undefined) {
      this.scrollX = centre * prefs.cellWidth - width / 2;
    } else {
      const firstKept = columnForIndex(read, read.trim.keep_start);
      this.scrollX = Math.max(0, (firstKept - 3) * prefs.cellWidth);
    }
  }

  // Flagged positions inside the kept region; recounted as the trim moves.
  computeFlags() {
    const read = this.read;
    const columns = [];
    let mixed = 0;
    for (let col = 0; col < read.n; col += 1) {
      const index = read.baseIndex[col];
      if (index < this.keep.start || index >= this.keep.end) continue;
      const isMixed = read.mixed[col] === 1;
      const quality = read.quality[col];
      const lowQuality =
        read.hasQuality && quality !== MISSING_QUALITY && quality < Q_LOW;
      if (isMixed) mixed += 1;
      if (isMixed || lowQuality || read.bases[col] === "N") columns.push(col);
    }
    const kept = this.keep.end - this.keep.start;
    this.flagCols = columns;
    this.mixedKept = mixed;
    this.mixedFlagged =
      mixed > 0 &&
      (mixed >= read.qc.mixed_min_count ||
        mixed >= read.qc.mixed_min_fraction * kept);
    this.renderDetails();
    this.renderFlagList();
    this.renderEditList();
  }

  // ---- panes ----------------------------------------------------------------

  // Fill the window from the viewer's top down, less FILL_GAP. Below
  // MIN_FILL_HEIGHT the panes keep their minimums and the page scrolls.
  fitToWindow() {
    if (!this.root.isConnected) return;
    const scroller = this.root.closest('[data-testid="stMain"]');
    const top =
      this.root.getBoundingClientRect().top +
      (scroller ? scroller.scrollTop : window.scrollY);
    const height = Math.max(
      MIN_FILL_HEIGHT,
      Math.floor(window.innerHeight - top - FILL_GAP),
    );
    if (height !== this.fillHeight) {
      this.fillHeight = height;
      this.root.style.height = `${height}px`;
    }
    this.layoutBottom();
  }

  layoutBottom() {
    const open = prefs.bottomOpen;
    this.root.classList.toggle("abi-tv-closed", !open);
    this.collapseBtn.textContent = open ? "▾" : "▴";
    this.collapseBtn.setAttribute("aria-expanded", String(open));
    this.collapseBtn.title = open
      ? "Hide the bottom pane"
      : "Show the bottom pane";
    this.collapseBtn.setAttribute("aria-label", this.collapseBtn.title);
    if (!open) {
      this.bottomEl.style.height = "";
      return;
    }
    const outer = (el) => {
      if (el.hidden) return 0;
      const style = getComputedStyle(el);
      return (
        el.offsetHeight +
        parseFloat(style.marginTop || "0") +
        parseFloat(style.marginBottom || "0")
      );
    };
    const total = this.fillHeight || this.root.clientHeight;
    const others = [
      this.toolbarEl,
      this.shortcutsEl,
      this.overviewRowEl,
      this.statusEl,
      this.dividerEl,
    ].reduce((sum, el) => sum + outer(el), 0);
    const room = total - others;
    const wanted = prefs.bottom ?? Math.round(room * DEFAULT_BOTTOM_SHARE);
    const height = clamp(
      wanted,
      MIN_BOTTOM_HEIGHT,
      Math.max(MIN_BOTTOM_HEIGHT, room - MIN_TRACE_HEIGHT),
    );
    this.bottomEl.style.height = `${height}px`;
  }

  // The tab shown: the Edits tab only for a read whose calls can be edited.
  currentTab() {
    const tab = prefs.bottomTab;
    return tab === "edits" && this.editsTab.hidden ? "sequence" : tab;
  }

  applyTab() {
    const tab = this.currentTab();
    for (const button of this.tabButtons) {
      button.setAttribute("aria-selected", String(button.dataset.tab === tab));
    }
    for (const panel of this.panels) panel.hidden = panel.dataset.panel !== tab;
    this.seqToolsEl.hidden = tab !== "sequence";
  }

  showTab(tab) {
    prefs.bottomTab = tab;
    prefs.bottomOpen = true;
    savePrefs();
    this.applyTab();
    this.layoutBottom();
    if (tab === "sequence") this.renderSequence(true);
  }

  // Why the base caller's call was flagged, or "not flagged": its letter,
  // its second peak (measured on the base caller's calls) and its quality.
  originalReason(was, quality, ratio, second) {
    const read = this.read;
    const reasons = [];
    if (was === "N") reasons.push("N: no base called");
    else if (!"ACGT".includes(was)) reasons.push(`mixed call (${was})`);
    if (second && ratio >= (read.qc.mixed_ratio_percent ?? 35))
      reasons.push(`second peak ${second} at ${ratio}%`);
    if (
      read.hasQuality &&
      quality != null &&
      quality !== MISSING_QUALITY &&
      quality < Q_LOW
    )
      reasons.push(`low quality, Q${quality}`);
    return reasons.length ? reasons.join("; ") : "not flagged";
  }

  // Every edit, in trace order: what the base caller called, what the call
  // is now, and how to undo it on its own.
  editRows() {
    const read = this.read;
    const edits = read.edits;
    const checked = `Q${edits.checkedQuality}`;
    const rows = [];
    for (const [col, edit] of edits.byCol) {
      const number = read.baseIndex[col] + 1;
      const now = read.bases[col];
      if (edit.kind === "added") {
        rows.push({
          col,
          order: read.peak[col],
          base: String(number),
          was: "—",
          now,
          quality: read.hasQuality ? `new, ${checked}` : "new",
          why: "a peak with no call",
          undo: "Remove it",
          action: () => this.removeCall(col),
        });
      } else {
        const wasQuality =
          read.hasQuality && edit.wasQuality != null
            ? `Q${edit.wasQuality} → ${checked}`
            : "—";
        rows.push({
          col,
          order: read.peak[col],
          base: String(number),
          was: edit.was,
          now,
          quality: wasQuality,
          why: this.originalReason(
            edit.was,
            edit.wasQuality,
            edit.wasRatio,
            edit.wasSecond,
          ),
          undo: `Restore ${edit.was}`,
          action: () =>
            this.requestCall(
              "restore",
              { index: read.baseIndex[col] },
              {
                label: `Base ${number} back to ${edit.was}`,
                sample: read.peak[col],
                select: true,
              },
            ),
        });
      }
    }
    for (const mark of edits.removed) {
      const where = this.betweenText(mark.col, mark.position);
      rows.push({
        col: Math.min(mark.col, read.n - 1),
        order: mark.position,
        base: where.replace(/^(between |before |after )bases? /, "$1"),
        was: mark.base,
        now: "—",
        quality:
          read.hasQuality && mark.quality != null ? `Q${mark.quality}` : "—",
        why: this.originalReason(
          mark.base,
          mark.quality,
          mark.ratio,
          mark.second,
        ),
        undo: "Put it back",
        action: () =>
          this.requestCall(
            "restore_removed",
            { source: mark.source },
            {
              label: `Put back ${mark.base} ${where}`,
              sample: mark.position,
              select: true,
            },
          ),
      });
    }
    return rows.sort((a, b) => a.order - b.order);
  }

  renderEditList() {
    const read = this.read;
    if (!read) return;
    const editable = this.canEditCalls();
    const wasHidden = this.editsTab.hidden;
    this.editsTab.hidden = !editable;
    const count = read.edits.count;
    this.editsTab.textContent = count ? `Edits · ${count}` : "Edits";
    this.root.querySelector(".abi-tv-legend-edits").hidden = !count;
    if (wasHidden !== this.editsTab.hidden) this.applyTab();
    if (!editable) {
      this.editListEl.replaceChildren();
      return;
    }
    if (!count) {
      const empty = document.createElement("p");
      empty.className = "abi-tv-empty";
      empty.textContent =
        `No calls edited. ${EDIT_KEY}+click a base to change or remove its call, ` +
        "or a peak with no call to add one. The trace itself never changes.";
      this.editListEl.replaceChildren(empty);
      return;
    }
    const table = document.createElement("table");
    table.className = "abi-tv-flagtable abi-tv-edittable";
    const head = table.createTHead().insertRow();
    for (const [label, kind] of [
      ["Base", "num"],
      ["Was", "call"],
      ["Now", "call"],
      ["Quality", "num"],
      ["Why it was flagged", ""],
      ["", ""],
    ]) {
      const th = document.createElement("th");
      th.textContent = label;
      if (kind === "num") th.className = "abi-tv-num";
      else if (kind === "call") th.className = "abi-tv-call";
      head.appendChild(th);
    }
    const body = table.createTBody();
    for (const edit of this.editRows()) {
      const row = body.insertRow();
      row.dataset.col = String(edit.col);
      for (const [text, kind] of [
        [edit.base, "num"],
        [edit.was, "call"],
        [edit.now, "call"],
        [edit.quality, "num"],
        [edit.why, ""],
      ]) {
        const cell = row.insertCell();
        cell.textContent = text;
        if (kind === "num") cell.className = "abi-tv-num";
        else if (kind === "call") cell.className = "abi-tv-call";
      }
      const cell = row.insertCell();
      cell.className = "abi-tv-num";
      const button = document.createElement("button");
      button.type = "button";
      button.className = "abi-tv-btn abi-tv-btn-small";
      button.textContent = edit.undo;
      button.addEventListener("click", (event) => {
        event.stopPropagation();
        edit.action();
      });
      cell.appendChild(button);
    }
    const foot = document.createElement("div");
    foot.className = "abi-tv-editfoot";
    const all = document.createElement("button");
    all.type = "button";
    all.className = "abi-tv-btn abi-tv-btn-small";
    all.textContent =
      count === 1 ? "Restore the base caller's call" : `Restore all ${count}`;
    all.addEventListener("click", () =>
      this.requestCall(
        "restore_all",
        {},
        {
          label: `Restored the base caller's calls (${count} edit${count === 1 ? "" : "s"})`,
          sample: null,
          select: false,
        },
      ),
    );
    const note = document.createElement("span");
    note.className = "abi-tv-editnote";
    note.textContent =
      "Each edit can be undone on its own, in any order, and Ctrl+Z undoes " +
      "the last one. The base caller's calls are never thrown away. Exports, " +
      "BLAST, alignments and assemblies use the calls as they are now.";
    foot.append(all, note);
    this.editListEl.replaceChildren(table, foot);
  }

  // What the file says about its run: the instrument, the plate well and when
  // it started, and the base caller's own scores, as a core facility quotes them.
  runRows(run) {
    const rows = [];
    if (run.instrument) rows.push(["Instrument", run.instrument]);
    if (run.well) rows.push(["Well", run.well]);
    if (run.run_start) rows.push(["Run started", run.run_start]);
    const scores = [
      run.trace_score != null ? `Trace ${run.trace_score}` : null,
      run.pup_score != null ? `PUP ${run.pup_score}` : null,
      run.crl_score != null ? `CRL ${fmtCount(run.crl_score)}` : null,
    ].filter(Boolean);
    if (scores.length) {
      rows.push([
        "Base caller's scores",
        scores.join(" · "),
        "From the file. Trace score: mean quality of the calls after the base " +
          "caller's own trim. PUP: how pure the peaks are. CRL: contiguous read " +
          "length, the longest stretch of good bases.",
      ]);
    }
    return rows;
  }

  editSummary() {
    const edits = this.read.edits;
    if (!edits.count) return `None · ${EDIT_KEY}+click a base to edit its call`;
    let changed = 0;
    let added = 0;
    for (const edit of edits.byCol.values())
      if (edit.kind === "added") added += 1;
      else changed += 1;
    const parts = [];
    if (changed) parts.push(`${changed} changed`);
    if (added) parts.push(`${added} added`);
    if (edits.removed.length) parts.push(`${edits.removed.length} removed`);
    const checked =
      changed || added
        ? ` · Q${edits.checkedQuality} for each call you set`
        : "";
    return `${parts.join(", ")}${checked}`;
  }

  renderDetails() {
    const read = this.read;
    if (!read) return;
    const kept = this.keep.end - this.keep.start;
    let total = 0;
    let counted = 0;
    let good = 0;
    for (let col = 0; col < read.n; col += 1) {
      const index = read.baseIndex[col];
      if (index < this.keep.start || index >= this.keep.end) continue;
      const quality = read.quality[col];
      if (quality === MISSING_QUALITY) continue;
      total += quality;
      counted += 1;
      if (quality >= 20) good += 1;
    }
    const withQuality = read.hasQuality && counted > 0;
    const trim = read.trim;
    const rows = [
      ["Read", read.name],
      ...(read.record && read.record !== read.name
        ? [["File", read.record]]
        : []),
      [
        "Shown",
        read.orientation === "reverse_complement"
          ? "Reverse-complemented"
          : "As read",
      ],
      ["Read length", `${read.sequenceLength} bp`],
      [
        "Kept",
        kept > 0
          ? `${this.keep.start + 1}–${this.keep.end} (${kept} bp)`
          : "Nothing kept",
      ],
      [
        "Trimmed",
        `${this.keep.start} left, ${read.sequenceLength - this.keep.end} right`,
      ],
      [
        "Quality trimming",
        trim.quality_trimmed
          ? `keeps ${trim.quality_start + 1}–${trim.quality_end}`
          : "removes nothing",
      ],
      [
        "Mean quality, kept",
        withQuality ? `Q${Math.round(total / counted)}` : "No qualities",
      ],
      [
        "Bases at Q20 or more, kept",
        withQuality ? `${good} of ${counted}` : "—",
      ],
      ["Mixed peaks, kept", String(this.mixedKept)],
      ...(read.edits.editable ? [["Calls edited", this.editSummary()]] : []),
      [
        "Minimum length",
        `${trim.min_length} bp${trim.passed_min_length === false ? " · not met" : ""}`,
      ],
      [
        "Checks",
        read.qc.flags.length
          ? read.qc.flags.map((flag) => flag.label).join(" · ")
          : "No flags",
      ],
      ...this.runRows(read.run),
    ];
    const items = rows.map(([term, value, title]) => {
      const item = document.createElement("div");
      // The file name gets a row of its own, so it isn't broken mid-name.
      if (term === "File") item.className = "abi-tv-details-wide";
      const dt = document.createElement("dt");
      dt.textContent = term;
      if (title) dt.title = title;
      const dd = document.createElement("dd");
      dd.textContent = value;
      item.append(dt, dd);
      return item;
    });
    this.detailsEl.replaceChildren(...items);
  }

  flagReason(col) {
    const read = this.read;
    if (read.mixed[col] === 1) {
      const second = read.secondBase[col];
      return second && second !== " "
        ? `Mixed peak: a second peak (${second}) at ${read.secondRatio[col]}% of the main one`
        : "Mixed call";
    }
    if (read.bases[col] === "N") return "N: no base called";
    return `Low quality (under Q${Q_LOW})`;
  }

  renderFlagList() {
    const read = this.read;
    if (!read) return;
    const columns = this.flagCols;
    this.flagsTab.textContent = `Flagged bases · ${columns.length}`;
    if (!columns.length) {
      const empty = document.createElement("p");
      empty.className = "abi-tv-empty";
      empty.textContent = "No flagged bases in the kept region.";
      this.flagListEl.replaceChildren(empty);
      return;
    }
    const table = document.createElement("table");
    table.className = "abi-tv-flagtable";
    const head = table.createTHead().insertRow();
    for (const [label, numeric] of [
      ["Base", true],
      ["Call", false],
      ["Quality", true],
      ["Why", false],
    ]) {
      const th = document.createElement("th");
      th.textContent = label;
      if (numeric) th.className = "abi-tv-num";
      head.appendChild(th);
    }
    const body = table.createTBody();
    for (const col of columns.slice(0, MAX_FLAG_ROWS)) {
      const row = body.insertRow();
      row.dataset.col = String(col);
      const quality = read.quality[col];
      const cells = [
        [String(read.baseIndex[col] + 1), true],
        [read.bases[col], "call"],
        [
          quality === MISSING_QUALITY || !read.hasQuality ? "—" : `Q${quality}`,
          true,
        ],
        [this.flagReason(col), false],
      ];
      for (const [text, kind] of cells) {
        const cell = row.insertCell();
        cell.textContent = text;
        if (kind === true) cell.className = "abi-tv-num";
        else if (kind === "call") cell.className = "abi-tv-call";
      }
    }
    const parts = [table];
    if (columns.length > MAX_FLAG_ROWS) {
      const more = document.createElement("p");
      more.className = "abi-tv-empty";
      more.textContent = `The first ${MAX_FLAG_ROWS} of ${columns.length}; Next flag steps through them all.`;
      parts.push(more);
    }
    this.flagListEl.replaceChildren(...parts);
  }

  // ---- theme ------------------------------------------------------------

  resolveColor(expression, property = "color") {
    this.probe.style[property] = "";
    this.probe.style[property] = expression;
    return getComputedStyle(this.probe)[property];
  }

  resolvePalette() {
    const background = this.resolveColor(
      "var(--st-background-color, #ffffff)",
      "backgroundColor",
    );
    const parsed = parseColor(background);
    const dark =
      parsed && parsed.a > 0 ? relativeLuminance(parsed) < 0.45 : false;
    const text = this.resolveColor(
      `var(--st-text-color, ${dark ? "#fafafa" : "#31333f"})`,
    );
    const textRgb = parseColor(text) || { r: 49, g: 51, b: 63 };
    return {
      dark,
      background:
        parsed && parsed.a > 0 ? background : dark ? "#0e1117" : "#ffffff",
      text,
      muted: `rgba(${textRgb.r}, ${textRgb.g}, ${textRgb.b}, 0.42)`,
      faint: `rgba(${textRgb.r}, ${textRgb.g}, ${textRgb.b}, 0.12)`,
      trace: dark ? DARK_TRACE : LIGHT_TRACE,
      qualityLow: this.resolveColor("var(--st-red-color, #ff4b4b)"),
      qualityMid: this.resolveColor("var(--st-yellow-color, #faca2b)"),
      // Blue, like the browser's own text selection, so it doesn't read as a quality colour.
      selection: this.resolveColor("var(--st-blue-color, #1c83e1)"),
      hit: this.resolveColor("var(--st-violet-color, #803df5)"),
      font: getComputedStyle(this.root).fontFamily,
      codeFont: getComputedStyle(this.seqEl).fontFamily,
    };
  }

  applyPalette() {
    const { trace, muted } = this.palette;
    for (const base of ["A", "C", "G", "T", "N"]) {
      this.root.style.setProperty(`--abi-tv-${base}`, trace[base]);
    }
    this.root.style.setProperty("--abi-tv-muted", muted);
  }

  // ---- preferences --------------------------------------------------------

  applyPrefsToControls() {
    this.applyTab();
    // The slider is logarithmic, so 1x sits near the middle of the rail.
    this.gainInput.value = String(Math.log2(prefs.gain));
    this.gainOut.textContent = `${prefs.gain.toFixed(2)}×`;
    this.autoBtn.setAttribute("aria-pressed", String(prefs.autoScale));
    this.baseColInput.checked = prefs.baseColours;
    for (const style of TEXT_STYLES) {
      this.root.classList.toggle(
        `abi-tv-text-${style}`,
        prefs.textStyle === style,
      );
    }
    for (const button of this.styleButtons) {
      button.setAttribute(
        "aria-pressed",
        String(button.dataset.style === prefs.textStyle),
      );
    }
  }

  setGain(value) {
    prefs.gain = clamp(Math.round(value * 20) / 20, MIN_GAIN, MAX_GAIN);
    // The slider is logarithmic, so 1x sits near the middle of the rail.
    this.gainInput.value = String(Math.log2(prefs.gain));
    this.gainOut.textContent = `${prefs.gain.toFixed(2)}×`;
    savePrefs();
    this.requestDraw();
  }

  setCellWidth(next, anchorPx) {
    const width = this.canvas.clientWidth || 1;
    const anchor = anchorPx ?? width / 2;
    const anchorColumn = (this.scrollX + anchor) / prefs.cellWidth;
    prefs.cellWidth = clamp(next, MIN_CELL, MAX_CELL);
    this.scrollX = anchorColumn * prefs.cellWidth - anchor;
    savePrefs();
    this.requestDraw();
  }

  // ---- geometry -----------------------------------------------------------

  columnAt(x) {
    return Math.floor((x + this.scrollX) / prefs.cellWidth);
  }

  keepColumns() {
    const read = this.read;
    return {
      left: columnForIndex(read, this.keep.start),
      right: columnForIndex(read, this.keep.end),
      qualityLeft: columnForIndex(read, read.trim.quality_start),
      qualityRight: columnForIndex(read, read.trim.quality_end),
    };
  }

  handleAt(x) {
    if (!this.read) return null;
    const { left, right } = this.keepColumns();
    const leftX = left * prefs.cellWidth - this.scrollX;
    const rightX = right * prefs.cellWidth - this.scrollX;
    if (Math.abs(x - leftX) <= HANDLE_HIT_PX) return "left";
    if (Math.abs(x - rightX) <= HANDLE_HIT_PX) return "right";
    return null;
  }

  ensureVisible(first, last) {
    const width = this.canvas.clientWidth;
    const x0 = first * prefs.cellWidth;
    const x1 = (last + 1) * prefs.cellWidth;
    if (x0 < this.scrollX || x1 > this.scrollX + width) {
      this.scrollX = x0 - Math.max(20, (width - (x1 - x0)) / 2);
    }
  }

  // ---- drawing ------------------------------------------------------------

  requestDraw() {
    if (this.frame) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = 0;
      this.draw();
      this.drawOverview();
    });
  }

  prepareCanvas(canvas, ctx) {
    const ratio = window.devicePixelRatio || 1;
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    if (!width || !height) return null;
    const pixelWidth = Math.round(width * ratio);
    const pixelHeight = Math.round(height * ratio);
    if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
      canvas.width = pixelWidth;
      canvas.height = pixelHeight;
    }
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    return { width, height };
  }

  draw() {
    const read = this.read;
    const ctx = this.ctx;
    const size = this.prepareCanvas(this.canvas, ctx);
    if (!size) return;
    const { width, height } = size;
    if (read) {
      const maxScroll = Math.max(0, read.n * prefs.cellWidth - width);
      this.scrollX = clamp(this.scrollX, 0, maxScroll);
    }
    this.paint(ctx, {
      width,
      height,
      scrollX: this.scrollX,
      cw: prefs.cellWidth,
      palette: this.palette,
      live: true,
      selection: this.sel,
      quality: true,
      edits: true,
      trimmed: "dim",
    });
  }

  // Draw the trace, from scrollX, into width × height. live adds what only
  // the screen has: the pointed-at column, Find matches and the trim handles.
  // An export (live false) picks the selection to show, the quality bars,
  // the edit marks, and trimmed ends greyed ("dim") or left out ("hide").
  paint(ctx, view) {
    const read = this.read;
    const { width, height } = view;
    const p = view.palette;
    ctx.fillStyle = p.background;
    ctx.fillRect(0, 0, width, height);
    if (!read) return;

    const cw = view.cw;
    const scrollX = view.scrollX;
    // An export names its columns, so nothing spills past its edges.
    const first = view.first ?? Math.max(0, Math.floor(scrollX / cw));
    const last =
      view.last ?? Math.min(read.n - 1, Math.ceil((scrollX + width) / cw));
    const X = (col) => col * cw - scrollX;
    const sampleX = (col, sample) => {
      const span = read.right[col] - read.left[col];
      const u = span > 0 ? (sample - read.left[col]) / span : 0.5;
      return (col + u) * cw - scrollX;
    };
    const bottom =
      height - LAYOUT.qualityHeight - LAYOUT.qualityGap - LAYOUT.bottomPad;
    const traceTop = LAYOUT.traceTop;
    const traceHeight = bottom - traceTop;
    const wholeReadScale = (traceHeight / read.signalScale) * prefs.gain;
    const autoScaleTarget = traceHeight * AUTO_SCALE_FILL * prefs.gain;
    const local = read.localScale;
    // Pixels per signal unit at fraction u (0..1) across column col. With
    // auto-scale, the reference is interpolated between column centres so the
    // trace has no steps at column edges.
    const yScaleAt = (col, u) => {
      if (!prefs.autoScale) return wholeReadScale;
      const here = local[col];
      const reference =
        u < 0.5
          ? local[Math.max(0, col - 1)] +
            (here - local[Math.max(0, col - 1)]) * (u + 0.5)
          : here + (local[Math.min(read.n - 1, col + 1)] - here) * (u - 0.5);
      return autoScaleTarget / reference;
    };
    const keep = this.keepColumns();

    // Hover column.
    if (view.live && this.hover >= first && this.hover <= last && !this.drag) {
      ctx.fillStyle = p.faint;
      ctx.globalAlpha = 0.5;
      ctx.fillRect(X(this.hover), 0, cw, height);
      ctx.globalAlpha = 1;
    }

    // Find matches.
    if (view.live && this.hits.length) {
      ctx.fillStyle = p.hit;
      for (let k = 0; k < this.hits.length; k += 1) {
        const [a, b] = this.hits[k];
        if (b < first || a > last) continue;
        ctx.globalAlpha = k === this.hitIndex ? 0.3 : 0.16;
        ctx.fillRect(X(a), 0, (b - a + 1) * cw, height);
      }
      ctx.globalAlpha = 1;
    }

    // Quality strip.
    const stripBottom = height - LAYOUT.bottomPad;
    const gap = cw > 4 ? 1 : 0;
    for (let col = first; view.quality && col <= last; col += 1) {
      const q = read.quality[col];
      if (q === MISSING_QUALITY) continue;
      const h = Math.max(1, (Math.min(q, 60) / 60) * LAYOUT.qualityHeight);
      ctx.fillStyle =
        q < Q_LOW ? p.qualityLow : q < Q_MID ? p.qualityMid : p.muted;
      ctx.globalAlpha = q < Q_MID ? 0.75 : 0.45;
      ctx.fillRect(X(col) + gap / 2, stripBottom - h, Math.max(1, cw - gap), h);
    }
    ctx.globalAlpha = 1;

    // Traces: each base's span [left, right) in samples is stretched across its column.
    ctx.save();
    ctx.beginPath();
    ctx.rect(0, traceTop - 6, width, bottom - traceTop + 7);
    ctx.clip();
    ctx.lineWidth = cw >= 4 ? 1.3 : 1;
    ctx.lineJoin = "round";
    for (const channel of read.channels) {
      const signal = channel.signal;
      ctx.strokeStyle = p.trace[channel.base] || p.trace.N;
      ctx.beginPath();
      let penDown = false;
      for (let col = first; col <= last; col += 1) {
        const a = read.left[col];
        const b = read.right[col];
        if (!(b > a)) {
          penDown = false;
          continue;
        }
        const x0 = X(col);
        const samples = b - a;
        if (samples <= cw * 2) {
          for (
            let s = Math.max(0, Math.ceil(a));
            s <= Math.floor(b) && s < signal.length;
            s += 1
          ) {
            const u = (s - a) / samples;
            const px = x0 + u * cw;
            const py = bottom - signal[s] * yScaleAt(col, u);
            if (penDown) ctx.lineTo(px, py);
            else {
              ctx.moveTo(px, py);
              penDown = true;
            }
          }
        } else {
          // More samples than pixels: keep each pixel's tallest sample so peaks survive.
          const buckets = Math.max(1, Math.round(cw));
          for (let k = 0; k < buckets; k += 1) {
            const s0 = Math.max(0, Math.ceil(a + (k * samples) / buckets));
            const s1 = Math.min(
              signal.length - 1,
              Math.floor(a + ((k + 1) * samples) / buckets),
            );
            let tallest = signal[Math.min(s0, signal.length - 1)];
            for (let s = s0 + 1; s <= s1; s += 1)
              if (signal[s] > tallest) tallest = signal[s];
            const u = (k + 0.5) / buckets;
            const px = x0 + u * cw;
            const py = bottom - tallest * yScaleAt(col, u);
            if (penDown) ctx.lineTo(px, py);
            else {
              ctx.moveTo(px, py);
              penDown = true;
            }
          }
        }
      }
      ctx.stroke();
    }
    ctx.restore();

    // Base letters (or colour blocks when columns are too narrow for letters).
    const coloured = prefs.baseColours;
    if (cw >= LETTER_MIN_CELL) {
      ctx.font = `600 ${clamp(Math.round(cw - 2), 10, 16)}px ${p.codeFont}`;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      for (let col = first; col <= last; col += 1) {
        const base = read.bases[col];
        ctx.fillStyle = coloured ? p.trace[base] || p.trace.N : p.text;
        ctx.fillText(base, X(col) + cw / 2, LAYOUT.letterCenter);
      }
    } else {
      for (let col = first; col <= last; col += 1) {
        const base = read.bases[col];
        ctx.fillStyle = coloured ? p.trace[base] || p.trace.N : p.muted;
        ctx.fillRect(X(col), LAYOUT.letterCenter - 4, Math.max(1, cw), 8);
      }
    }

    // Mixed-peak marks under the letters (kept region only).
    ctx.fillStyle = FLAG_COLOUR;
    for (let col = first; col <= last; col += 1) {
      if (read.mixed[col] !== 1) continue;
      const index = read.baseIndex[col];
      if (index < this.keep.start || index >= this.keep.end) continue;
      const inset = cw > 6 ? 1.5 : 0;
      ctx.fillRect(
        X(col) + inset,
        LAYOUT.flagTop,
        Math.max(1, cw - inset * 2),
        3,
      );
    }

    // Calls you changed or added: a line under the letter (and a dot under
    // that for a call you added). Calls you removed: a red line where each
    // was, faint down through the trace.
    const edits = read.edits;
    if (view.edits && edits.byCol.size) {
      ctx.fillStyle = p.text;
      const inset = cw > 6 ? 1.5 : 0;
      for (const [col, edit] of edits.byCol) {
        if (col < first || col > last) continue;
        ctx.fillRect(
          X(col) + inset,
          LAYOUT.flagTop,
          Math.max(1, cw - inset * 2),
          2.5,
        );
        if (edit.kind === "added" && cw >= 4) {
          ctx.beginPath();
          ctx.arc(X(col) + cw / 2, LAYOUT.flagTop + 6.5, 2, 0, Math.PI * 2);
          ctx.fill();
        }
      }
    }
    if (view.edits && edits.removed.length) {
      ctx.fillStyle = REMOVED_COLOUR;
      const reach = view.live ? 1 : 0;
      for (const mark of edits.removed) {
        if (mark.col < first - reach || mark.col > last + reach) continue;
        const x = sampleX(mark.col, mark.position);
        ctx.fillRect(
          x - 1,
          LAYOUT.letterCenter - 8,
          2,
          LAYOUT.flagTop + 3 - (LAYOUT.letterCenter - 8),
        );
        ctx.globalAlpha = 0.4;
        ctx.fillRect(x - 0.5, traceTop, 1, bottom - traceTop);
        ctx.globalAlpha = 1;
      }
    }

    // Ruler (1-based base numbers in display orientation).
    const step = cw >= LETTER_MIN_CELL ? 10 : cw >= 3 ? 50 : 100;
    ctx.font = `11px ${p.font}`;
    ctx.fillStyle = p.muted;
    ctx.textAlign = "center";
    ctx.textBaseline = "alphabetic";
    for (let col = first; col <= last; col += 1) {
      const number = read.baseIndex[col] + 1;
      if (number % step !== 0) continue;
      const x = X(col) + cw / 2;
      ctx.fillText(String(number), x, LAYOUT.rulerBaseline);
      ctx.fillRect(x - 0.5, LAYOUT.rulerBaseline + 3, 1, 4);
    }

    // Trimmed regions: washed out; hatched where quality trimming removed them.
    const washTo = stripBottom - LAYOUT.qualityHeight - 2;
    const leftX = X(keep.left);
    const rightX = X(keep.right);
    if (view.trimmed !== "hide") {
      ctx.fillStyle = p.background;
      ctx.globalAlpha = 0.62;
      if (leftX > 0) ctx.fillRect(0, 0, leftX, washTo);
      if (rightX < width) ctx.fillRect(rightX, 0, width - rightX, washTo);
      ctx.globalAlpha = 1;
      this.drawHatch(
        ctx,
        0,
        Math.min(X(keep.qualityLeft), width),
        washTo,
        0,
        p,
      );
      this.drawHatch(
        ctx,
        Math.max(X(keep.qualityRight), 0),
        width,
        washTo,
        0,
        p,
      );
    }

    // Selection.
    const sel = view.selection;
    if (sel) {
      ctx.fillStyle = p.selection;
      ctx.globalAlpha = p.dark ? 0.28 : 0.18;
      ctx.fillRect(X(sel[0]), 0, (sel[1] - sel[0] + 1) * cw, height);
      ctx.globalAlpha = 1;
    }
    if (!view.live) return;

    // Trim handles, each labelled with the kept base next to it.
    const handles = [
      { x: leftX, label: String(this.keep.start + 1) },
      { x: rightX, label: String(this.keep.end) },
    ];
    ctx.strokeStyle = p.text;
    ctx.globalAlpha = this.pending ? 0.4 : 0.7;
    ctx.lineWidth = 1.5;
    ctx.setLineDash([5, 4]);
    for (const { x } of handles) {
      if (x < -40 || x > width + 40) continue;
      ctx.beginPath();
      ctx.moveTo(x, LAYOUT.rulerBaseline + 6);
      ctx.lineTo(x, height);
      ctx.stroke();
    }
    ctx.setLineDash([]);
    ctx.globalAlpha = this.pending ? 0.6 : 1;
    ctx.font = `600 11px ${p.font}`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    if (this.keep.end > this.keep.start) {
      for (const { x, label } of handles) {
        if (x < -40 || x > width + 40) continue;
        const labelWidth = Math.max(18, ctx.measureText(label).width + 10);
        const labelX = clamp(x - labelWidth / 2, 2, width - labelWidth - 2);
        const labelY = traceTop + 2;
        ctx.fillStyle = p.text;
        ctx.beginPath();
        ctx.roundRect(labelX, labelY, labelWidth, 16, 3);
        ctx.fill();
        ctx.fillStyle = p.background;
        ctx.fillText(label, labelX + labelWidth / 2, labelY + 8.5);
      }
    }
    ctx.globalAlpha = 1;
  }

  // ---- export ---------------------------------------------------------------

  // The light theme's colours, for an export on white whatever the app shows.
  whitePalette() {
    return {
      ...this.palette,
      dark: false,
      background: "#ffffff",
      text: "#31333f",
      muted: "rgba(49, 51, 63, 0.42)",
      faint: "rgba(49, 51, 63, 0.12)",
      trace: LIGHT_TRACE,
      qualityLow: "#ff4b4b",
      qualityMid: "#faca2b",
      selection: "#1c83e1",
      hit: "#803df5",
    };
  }

  // The Export view panel: what to export, how, and a preview.
  openExport() {
    const read = this.read;
    if (!read || this.exportPanel) return;
    this.closeMenu();
    this.hideTip();
    const cw = prefs.cellWidth;
    const view = this.canvas.clientWidth || 800;
    const number = (col) => read.baseIndex[col] + 1;
    const shownFirst = clamp(Math.floor(this.scrollX / cw), 0, read.n - 1);
    const shownLast = clamp(
      Math.ceil((this.scrollX + view) / cw) - 1,
      shownFirst,
      read.n - 1,
    );
    const sel = this.sel ? [...this.sel] : null;
    const keep = this.keepColumns();
    const keptFirst = keep.left;
    const keptLast = keep.right - 1;
    const span = (a, b) =>
      `${number(Math.min(a, b))}–${number(Math.max(a, b))}`;
    const edited = read.edits.count;
    const spec = [
      {
        key: "what",
        label: "What",
        type: "choice",
        choices: [
          {
            value: "shown",
            label: "The bases shown",
            note: span(shownFirst, shownLast),
          },
          {
            value: "selection",
            label: "The selected bases",
            note: sel ? span(sel[0], sel[1]) : "",
            hidden: () => !sel,
          },
          { value: "range", label: "A range" },
          {
            value: "kept",
            label: "The kept bases",
            note: keptLast >= keptFirst ? span(keptFirst, keptLast) : "",
            hidden: () => keptLast < keptFirst,
          },
          {
            value: "all",
            label: "The whole read",
            note: `${fmtCount(read.n)} bases`,
          },
        ],
      },
      {
        type: "range",
        label: "Range",
        unit: `of 1–${fmtCount(read.n)}`,
        showIf: (options) => options.what === "range",
      },
      {
        key: "perRow",
        label: "Bases per row",
        type: "choice",
        choices: [
          { value: "50", label: "50" },
          { value: "100", label: "100" },
          { value: "150", label: "150" },
          { value: "one", label: "All in one row" },
        ],
      },
      {
        key: "height",
        label: "Trace height",
        type: "choice",
        choices: [
          { value: "short", label: "Short" },
          { value: "medium", label: "Medium" },
          { value: "tall", label: "Tall" },
        ],
      },
      {
        key: "include",
        label: "Include",
        type: "checks",
        choices: [
          { value: "title", label: "The read's name and bases" },
          { value: "quality", label: "Quality bars" },
          {
            value: "edits",
            label: "Marks on calls you edited",
            hidden: () => !edited,
          },
          {
            value: "highlight",
            label: "The selection, highlighted",
            hidden: (o) => !sel || o.what === "selection",
          },
        ],
      },
      {
        key: "trimmed",
        label: "Trimmed ends",
        type: "choice",
        choices: [
          { value: "dim", label: "Greyed, as on screen" },
          { value: "hide", label: "Left out" },
        ],
      },
      {
        key: "background",
        label: "Background",
        type: "choice",
        choices: [
          { value: "white", label: "White, for slides and papers" },
          { value: "screen", label: "As on screen" },
        ],
      },
      {
        key: "format",
        label: "Format",
        type: "choice",
        choices: [
          { value: "png", label: `PNG, ${FIGURE_PNG_SCALE}× sharp` },
          { value: "svg", label: "SVG, to edit" },
        ],
      },
    ];
    const initial = sel || [shownFirst, shownLast];
    const options = {
      what: sel && sel[1] > sel[0] ? "selection" : "shown",
      from: String(number(Math.min(...initial))),
      to: String(number(Math.max(...initial))),
      perRow: "100",
      height: "medium",
      title: true,
      quality: true,
      edits: true,
      highlight: true,
      trimmed: "dim",
      background: "white",
      format: "png",
    };
    const build = (o) => {
      let a;
      let b;
      if (o.what === "selection" && sel) [a, b] = [sel[0], sel[1]];
      else if (o.what === "kept") [a, b] = [keptFirst, keptLast];
      else if (o.what === "all") [a, b] = [0, read.n - 1];
      else if (o.what === "range") {
        const from = Number(o.from);
        const to = Number(o.to);
        if (
          !Number.isInteger(from) ||
          !Number.isInteger(to) ||
          !o.from ||
          !o.to
        )
          return { error: "Type the first and last base of the range." };
        if (Math.min(from, to) < 1) return { error: "Bases start at 1." };
        if (Math.max(from, to) > read.n)
          return { error: `The read has ${fmtCount(read.n)} bases.` };
        a = columnForIndex(read, Math.min(from, to) - 1);
        b = columnForIndex(read, Math.max(from, to) - 1);
      } else [a, b] = [shownFirst, shownLast];
      if (o.trimmed === "hide") {
        a = Math.max(a, keptFirst);
        b = Math.min(b, keptLast);
        if (b < a)
          return {
            error:
              "Those bases are all trimmed off. Choose Greyed under Trimmed ends to include them.",
          };
      }
      const count = b - a + 1;
      const perRow =
        o.perRow === "one" ? count : Math.min(count, Number(o.perRow) || 100);
      const rows = Math.ceil(count / perRow);
      const traceHeight =
        { short: 110, medium: 170, tall: 250 }[o.height] || 170;
      const rowHeight =
        LAYOUT.traceTop +
        traceHeight +
        LAYOUT.qualityGap +
        LAYOUT.qualityHeight +
        LAYOUT.bottomPad;
      const pad = 16;
      const rowGap = 18;
      const palette =
        o.background === "screen" ? this.palette : this.whitePalette();
      let title = "";
      if (o.title) {
        title = `${read.name} · bases ${span(a, b)}`;
        if (read.orientation !== "forward") title += " · reverse complement";
        if (o.edits && edited)
          title += ` · ${edited} call${edited === 1 ? "" : "s"} edited`;
      }
      const titleHeight = title ? 26 : 0;
      const titleFont = `600 13px ${palette.font}`;
      let titleWidth = 0;
      if (title) {
        figureProbe ||= document.createElement("canvas").getContext("2d");
        figureProbe.font = titleFont;
        titleWidth = Math.ceil(figureProbe.measureText(title).width);
      }
      const width = pad * 2 + Math.max(perRow * cw, titleWidth);
      const height =
        pad * 2 + titleHeight + rows * rowHeight + (rows - 1) * rowGap;
      // Highlighting the selection only says something beside other bases.
      const selection =
        o.highlight && sel && o.what !== "selection" ? sel : null;
      const paint = (ctx) => {
        ctx.fillStyle = palette.background;
        ctx.fillRect(0, 0, width, height);
        if (title) {
          ctx.font = titleFont;
          ctx.fillStyle = palette.text;
          ctx.textAlign = "left";
          ctx.textBaseline = "alphabetic";
          ctx.fillText(title, pad, pad + 13);
        }
        for (let row = 0; row < rows; row += 1) {
          const c0 = a + row * perRow;
          const c1 = Math.min(b, c0 + perRow - 1);
          const rowWidth = (c1 - c0 + 1) * cw;
          ctx.save();
          ctx.translate(pad, pad + titleHeight + row * (rowHeight + rowGap));
          // Room either side for a base number at the row's edge.
          ctx.beginPath();
          ctx.rect(-pad, 0, rowWidth + pad * 2, rowHeight);
          ctx.clip();
          this.paint(ctx, {
            width: rowWidth,
            height: rowHeight,
            first: c0,
            last: c1,
            scrollX: c0 * cw,
            cw,
            palette,
            live: false,
            selection,
            quality: o.quality,
            edits: o.edits,
            trimmed: o.trimmed,
          });
          ctx.restore();
        }
      };
      return {
        figure: { width, height, paint },
        name: `${figureFileStem(read.name.replace(/\.[^.]+$/, ""), "read")} bases ${number(a)}-${number(b)}`,
        note: rows > 1 ? `${rows} rows` : "",
      };
    };
    this.exportPanel = new FigureExportPanel({
      host: this.root,
      title: "Export view",
      spec,
      options,
      build,
      prefsKey: "trace",
      remember: [
        "perRow",
        "height",
        "title",
        "quality",
        "edits",
        "highlight",
        "trimmed",
        "background",
        "format",
      ],
    });
    this.exportPanel.onClose = () => {
      this.exportPanel = null;
      this.exportBtn.focus({ preventScroll: true });
    };
  }

  drawHatch(ctx, x0, x1, y1, y0 = 0, palette = this.palette) {
    if (x1 <= x0) return;
    ctx.save();
    ctx.beginPath();
    ctx.rect(x0, y0, x1 - x0, y1 - y0);
    ctx.clip();
    ctx.strokeStyle = palette.muted;
    ctx.globalAlpha = 0.35;
    ctx.lineWidth = 1;
    ctx.beginPath();
    const spacing = 8;
    const rise = y1 - y0;
    for (let x = x0 - rise - (x0 % spacing); x < x1 + spacing; x += spacing) {
      ctx.moveTo(x, y1);
      ctx.lineTo(x + rise, y0);
    }
    ctx.stroke();
    ctx.restore();
  }

  // The whole read at a glance: squeezed trace, quality bars, trims, flags
  // and find matches, with a box marking what the trace above shows.
  overviewBox() {
    const read = this.read;
    const width = this.overview.clientWidth || 1;
    const perColumn = width / read.n;
    const viewColumns = (this.canvas.clientWidth || 1) / prefs.cellWidth;
    const left = (this.scrollX / prefs.cellWidth) * perColumn;
    return {
      perColumn,
      left,
      right: Math.min(width, left + viewColumns * perColumn),
    };
  }

  drawOverview() {
    const read = this.read;
    const ctx = this.octx;
    const size = this.prepareCanvas(this.overview, ctx);
    if (!size) return;
    const { width, height } = size;
    const p = this.palette;
    ctx.clearRect(0, 0, width, height);
    if (!read) return;
    const perColumn = width / read.n;
    const X = (col) => col * perColumn;

    // Squeezed trace, on the whole-read scale.
    const traceBottom = OVERVIEW.traceTop + OVERVIEW.traceHeight;
    ctx.lineWidth = 1;
    ctx.globalAlpha = 0.85;
    for (const { base, maxima } of read.columnMax) {
      ctx.strokeStyle = p.trace[base] || p.trace.N;
      ctx.beginPath();
      for (let col = 0; col < read.n; col += 1) {
        const level = Math.min(1, maxima[col] / read.signalScale);
        const x = X(col + 0.5);
        const y = traceBottom - level * OVERVIEW.traceHeight;
        if (col === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.stroke();
    }

    // Quality bars.
    const barWidth = Math.max(1, perColumn);
    for (let col = 0; col < read.n; col += 1) {
      const q = read.quality[col];
      if (q === MISSING_QUALITY) continue;
      const h = Math.max(1.5, (Math.min(q, 60) / 60) * OVERVIEW.qualityHeight);
      ctx.fillStyle =
        q < Q_LOW ? p.qualityLow : q < Q_MID ? p.qualityMid : p.muted;
      ctx.globalAlpha = q < Q_MID ? 0.85 : 0.5;
      ctx.fillRect(X(col), height - 2 - h, barWidth, h);
    }
    ctx.globalAlpha = 1;

    // Trimmed ends.
    const keep = this.keepColumns();
    ctx.fillStyle = p.background;
    ctx.globalAlpha = 0.6;
    ctx.fillRect(0, 0, X(keep.left), height);
    ctx.fillRect(X(keep.right), 0, width - X(keep.right), height);
    ctx.globalAlpha = 1;
    this.drawHatch(ctx, 0, X(keep.left), height);
    this.drawHatch(ctx, X(keep.right), width, height);

    // Find matches (full height) and mixed peaks (ticks along the top).
    ctx.fillStyle = p.hit;
    for (let k = 0; k < this.hits.length; k += 1) {
      const [a, b] = this.hits[k];
      ctx.globalAlpha = k === this.hitIndex ? 1 : 0.7;
      ctx.fillRect(X(a), 0, Math.max(2, (b - a + 1) * perColumn), height);
    }
    ctx.globalAlpha = 1;
    ctx.fillStyle = FLAG_COLOUR;
    for (const col of this.flagCols) {
      if (read.mixed[col] !== 1) continue;
      ctx.fillRect(X(col), 0, Math.max(2, perColumn), 9);
    }

    // View box with grab handles on its edges.
    const box = this.overviewBox();
    ctx.fillStyle = p.text;
    ctx.globalAlpha = 0.08;
    ctx.fillRect(box.left, 1, box.right - box.left, height - 2);
    ctx.globalAlpha = 0.85;
    ctx.strokeStyle = p.text;
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.roundRect(
      box.left + 0.75,
      1.25,
      Math.max(2, box.right - box.left - 1.5),
      height - 2.5,
      4,
    );
    ctx.stroke();
    ctx.globalAlpha = 1;
    for (const x of [box.left, box.right]) {
      ctx.beginPath();
      ctx.roundRect(clamp(x - 2, 0, width - 4), height / 2 - 9, 4, 18, 2);
      ctx.fill();
    }
  }

  // ---- sequence text ------------------------------------------------------

  charWidth() {
    this.probe.style.fontFamily = getComputedStyle(this.seqEl).fontFamily;
    this.probe.style.fontSize = getComputedStyle(this.seqEl).fontSize;
    this.probe.textContent = "ACGTACGTAC";
    const width = this.probe.getBoundingClientRect().width / 10;
    this.probe.textContent = "";
    return width || 8;
  }

  renderSequence(force) {
    const read = this.read;
    if (!read) return;
    const available = this.seqEl.clientWidth || this.root.clientWidth || 600;
    const charW = this.charWidth();
    const digits = String(read.sequenceLength).length;
    const numberWidth = (digits + 1.2) * charW;
    const groups = Math.max(
      1,
      Math.floor((available - numberWidth) / ((BASES_PER_GROUP + 1) * charW)),
    );
    const perLine = groups * BASES_PER_GROUP;
    if (!force && perLine === this.perLine) return;
    this.perLine = perLine;

    const fragment = document.createDocumentFragment();
    const spans = new Array(read.n);
    for (let lineStart = 0; lineStart < read.n; lineStart += perLine) {
      const line = document.createElement("div");
      line.className = "abi-tv-line";
      const number = document.createElement("span");
      number.className = "abi-tv-ln";
      number.style.width = `${digits + 1.2}ch`;
      number.textContent = String(read.baseIndex[lineStart] + 1);
      line.appendChild(number);
      const lineEnd = Math.min(read.n, lineStart + perLine);
      for (
        let groupStart = lineStart;
        groupStart < lineEnd;
        groupStart += BASES_PER_GROUP
      ) {
        const group = document.createElement("span");
        group.className = "abi-tv-grp";
        const groupEnd = Math.min(lineEnd, groupStart + BASES_PER_GROUP);
        for (let col = groupStart; col < groupEnd; col += 1) {
          const span = document.createElement("span");
          span.dataset.col = String(col);
          span.textContent = read.bases[col];
          spans[col] = span;
          group.appendChild(span);
        }
        line.appendChild(group);
      }
      fragment.appendChild(line);
    }
    this.seqEl.replaceChildren(fragment);
    this.spans = spans;
    this.styleSequence();
    if (this.sel) this.selectColumns(this.sel[0], this.sel[1], false);
  }

  styleSequence() {
    const read = this.read;
    if (!read) return;
    const inHit = new Uint8Array(read.n);
    for (const [a, b] of this.hits) inHit.fill(1, a, b + 1);
    const removedBefore = new Set();
    let removedAfterLast = false;
    for (const mark of read.edits.removed) {
      if (mark.before < read.n) removedBefore.add(mark.before);
      else removedAfterLast = true;
    }
    for (let col = 0; col < read.n; col += 1) {
      const span = this.spans[col];
      if (!span) continue;
      const index = read.baseIndex[col];
      const base = read.bases[col];
      const q = read.quality[col];
      const kept = index >= this.keep.start && index < this.keep.end;
      const classes = [`abi-tv-b-${"ACGT".includes(base) ? base : "N"}`];
      if (q !== MISSING_QUALITY && q < Q_LOW) classes.push("abi-tv-q-lo");
      else if (q !== MISSING_QUALITY && q < Q_MID) classes.push("abi-tv-q-mid");
      if (!kept) classes.push("abi-tv-cut");
      else if (read.mixed[col] === 1) classes.push("abi-tv-mixed");
      if (inHit[col]) classes.push("abi-tv-hit");
      if (read.edits.byCol.has(col)) classes.push("abi-tv-edited");
      if (removedBefore.has(col)) classes.push("abi-tv-removed-before");
      if (removedAfterLast && col === read.n - 1)
        classes.push("abi-tv-removed-after");
      span.className = classes.join(" ");
    }
  }

  // ---- selection ----------------------------------------------------------

  selectColumns(a, b, scroll = true) {
    const read = this.read;
    if (!read || !this.spans.length) return;
    const lo = clamp(Math.min(a, b), 0, read.n - 1);
    const hi = clamp(Math.max(a, b), 0, read.n - 1);
    const range = document.createRange();
    range.setStartBefore(this.spans[lo]);
    range.setEndAfter(this.spans[hi]);
    const selection = document.getSelection();
    selection.removeAllRanges();
    selection.addRange(range);
    this.sel = [lo, hi];
    this.selAnchor = a <= b ? lo : hi;
    if (scroll) {
      this.ensureVisible(lo, hi);
      this.revealInText(lo);
    }
    this.updateStatus();
    this.requestDraw();
  }

  clearSelection() {
    document.getSelection().removeAllRanges();
    this.sel = null;
    this.updateStatus();
    this.requestDraw();
  }

  selectionInSequence(selection) {
    if (!selection || !selection.rangeCount) return null;
    const range = selection.getRangeAt(0);
    if (!this.seqEl.contains(range.commonAncestorContainer)) return null;
    return range;
  }

  onSelectionChange() {
    const read = this.read;
    if (!read) return;
    const selection = document.getSelection();
    const range = this.selectionInSequence(selection);
    if (!range || selection.isCollapsed) {
      if (this.sel && !this.drag) {
        this.sel = null;
        this.updateStatus();
        this.requestDraw();
      }
      return;
    }
    let first = -1;
    let last = -1;
    for (let col = 0; col < read.n; col += 1) {
      if (range.intersectsNode(this.spans[col])) {
        if (first < 0) first = col;
        last = col;
      }
    }
    if (first < 0) return;
    if (
      range.endContainer.nodeType === Node.TEXT_NODE &&
      range.endOffset === 0 &&
      last > first
    )
      last -= 1;
    if (
      range.startContainer.nodeType === Node.TEXT_NODE &&
      range.startOffset === range.startContainer.length &&
      first < last
    ) {
      first += 1;
    }
    if (this.sel && this.sel[0] === first && this.sel[1] === last) return;
    this.sel = [first, last];
    this.selAnchor = first;
    this.ensureVisible(first, last);
    this.updateStatus();
    this.requestDraw();
  }

  // The base nearest a point in the sequence text: the line under (or
  // nearest) the pointer, then the base under (or nearest) it on that line.
  // The gaps between groups of ten, the line numbers and the space between
  // lines count too, so a press or a right-click there still finds a base.
  columnAtPoint(clientX, clientY) {
    const lines = this.seqEl.children;
    if (!this.read || !lines.length) return -1;
    let line = lines[lines.length - 1];
    for (const candidate of lines)
      if (clientY < candidate.getBoundingClientRect().bottom) {
        line = candidate;
        break;
      }
    const spans = line.querySelectorAll("span[data-col]");
    if (!spans.length) return -1;
    let box = spans[0].getBoundingClientRect();
    for (let k = 0; k < spans.length; k += 1) {
      const next =
        k + 1 < spans.length ? spans[k + 1].getBoundingClientRect() : null;
      // Halfway across any gap to the next base.
      if (!next || clientX < (box.right + next.left) / 2)
        return Number(spans[k].dataset.col);
      box = next;
    }
    return Number(spans[spans.length - 1].dataset.col);
  }

  // The drag's moving end, from the pointer, counted as inside the text's
  // pane (which scrolls on, see textAutoScroll).
  textDragTo() {
    const drag = this.textDrag;
    if (!drag) return;
    const box = this.seqPanel.getBoundingClientRect();
    const y = clamp(drag.y, box.top + 1, box.bottom - 1);
    const col = this.columnAtPoint(drag.x, y);
    if (col < 0) return;
    this.selectColumns(drag.anchor, col, false);
    this.ensureVisible(col, col);
  }

  textAutoScroll() {
    if (this.textScrollFrame) return;
    const step = () => {
      this.textScrollFrame = 0;
      const drag = this.textDrag;
      if (!drag) return;
      const pane = this.seqPanel;
      const box = pane.getBoundingClientRect();
      let dy = 0;
      if (drag.y < box.top + AUTOSCROLL_EDGE)
        dy = -Math.min(30, 1 + (box.top + AUTOSCROLL_EDGE - drag.y) / 4);
      else if (drag.y > box.bottom - AUTOSCROLL_EDGE)
        dy = Math.min(30, 1 + (drag.y - box.bottom + AUTOSCROLL_EDGE) / 4);
      if (!dy) return;
      const before = pane.scrollTop;
      pane.scrollTop = before + dy;
      if (pane.scrollTop === before) return;
      this.textDragTo();
      this.textScrollFrame = requestAnimationFrame(step);
    };
    this.textScrollFrame = requestAnimationFrame(step);
  }

  onCopy(event) {
    if (
      !this.read ||
      !this.sel ||
      !this.selectionInSequence(document.getSelection())
    )
      return;
    event.clipboardData.setData(
      "text/plain",
      this.read.bases.slice(this.sel[0], this.sel[1] + 1),
    );
    event.preventDefault();
  }

  // ---- find and flags -------------------------------------------------------

  runFind(jump) {
    const read = this.read;
    if (!read) return;
    // A number or a range: Enter goes there (see goTo).
    this.goTarget = parseGoTo(this.findInput.value);
    if (this.goTarget) {
      this.hits = [];
      this.hitIndex = -1;
      this.findCount.textContent = this.goToText(this.goTarget);
      if (this.spans.length) this.styleSequence();
      this.requestDraw();
      return;
    }
    if (partialGoTo(this.findInput.value)) {
      this.hits = [];
      this.hitIndex = -1;
      this.findCount.textContent = "Type where the range ends";
      if (this.spans.length) this.styleSequence();
      this.requestDraw();
      return;
    }
    const { query, hits, valid } = findMatches(
      read.bases,
      this.findInput.value,
    );
    this.hits = hits;
    this.hitIndex = -1;
    if (!query) this.findCount.textContent = "";
    else if (!valid) this.findCount.textContent = "Use DNA letters only";
    else if (query.length < 2) this.findCount.textContent = "";
    else if (!hits.length) this.findCount.textContent = "No matches";
    else
      this.findCount.textContent = `${hits.length} match${hits.length === 1 ? "" : "es"} · both strands`;
    if (this.spans.length) this.styleSequence();
    if (jump && hits.length) this.stepHit(1);
    this.requestDraw();
  }

  // What Enter would do with a base number or range, or why it can't.
  goToText([first, last]) {
    const length = this.read.sequenceLength;
    if (Math.min(first, last) < 1) return "Bases start at 1";
    if (Math.max(first, last) > length)
      return `Past the end · the read is ${length} bp`;
    return first === last
      ? `Enter: go to base ${first}`
      : `Enter: select ${Math.min(first, last)}–${Math.max(first, last)}`;
  }

  // Select a base, or bases first–last (base numbers as shown, 1-based),
  // and show them in the trace and the text.
  goTo([first, last]) {
    const read = this.read;
    if (!read) return false;
    const lo = Math.min(first, last);
    const hi = Math.max(first, last);
    if (lo < 1 || hi > read.sequenceLength) return false;
    const a = clamp(columnForIndex(read, lo - 1), 0, read.n - 1);
    const b = clamp(columnForIndex(read, hi - 1), 0, read.n - 1);
    this.selectColumns(a, b);
    this.findCount.textContent =
      lo === hi ? `Base ${lo}` : `Selected ${lo}–${hi}`;
    return true;
  }

  // Scroll the sequence text (when its tab is open) to show a base, if it
  // is out of view.
  revealInText(col) {
    const span = this.spans[col];
    const pane = this.seqPanel;
    if (!span || !pane || pane.hidden || !pane.offsetParent) return;
    const box = pane.getBoundingClientRect();
    const at = span.getBoundingClientRect();
    if (at.top >= box.top && at.bottom <= box.bottom) return;
    pane.scrollTop += at.top - box.top - (box.height - at.height) / 2;
  }

  stepHit(direction) {
    if (!this.hits.length) return;
    const count = this.hits.length;
    if (this.hitIndex < 0) {
      const from = this.columnAt(0);
      const next = this.hits.findIndex(([a]) => a >= from);
      this.hitIndex = direction > 0 ? (next < 0 ? 0 : next) : count - 1;
    } else {
      this.hitIndex = (this.hitIndex + direction + count) % count;
    }
    const [a, b] = this.hits[this.hitIndex];
    this.findCount.textContent = `${this.hitIndex + 1} of ${count} · both strands`;
    this.selectColumns(a, b);
  }

  stepFlag(direction) {
    this.stepColumns(this.flagCols, direction);
  }

  stepColumns(columns, direction) {
    if (!columns.length) return;
    const from = this.sel
      ? direction > 0
        ? this.sel[1]
        : this.sel[0]
      : this.columnAt(this.canvas.clientWidth / 2) - direction;
    let target;
    if (direction > 0) {
      target = columns.find((col) => col > from) ?? columns[0];
    } else {
      target = [...columns].reverse().find((col) => col < from);
      if (target === undefined) target = columns[columns.length - 1];
    }
    this.selectColumns(target, target);
    this.canvas.focus({ preventScroll: true });
  }

  // ---- status -------------------------------------------------------------

  badge(text, tone) {
    const badge = document.createElement("span");
    badge.className = `abi-tv-badge abi-tv-badge-${tone}`;
    badge.textContent = text;
    return badge;
  }

  updateStatus() {
    const read = this.read;
    if (!read) return;

    const badges = read.qc.flags.map((flag) =>
      this.badge(flag.label, flag.severity === "error" ? "error" : "warning"),
    );
    if (this.mixedFlagged) {
      badges.push(
        this.badge(
          `${this.mixedKept} mixed peak${this.mixedKept === 1 ? "" : "s"}`,
          "warning",
        ),
      );
    }
    if (!badges.length) badges.push(this.badge("Read OK", "ok"));
    if (read.edits.count) {
      const count = read.edits.count;
      const edited = this.badge(
        `${count} call${count === 1 ? "" : "s"} edited`,
        "edit",
      );
      // It opens the Edits tab.
      const open = document.createElement("button");
      open.type = "button";
      open.className = "abi-tv-badge-btn";
      open.title = "Show the edits (E and Shift + E step through them)";
      open.addEventListener("click", () => this.showTab("edits"));
      open.appendChild(edited);
      badges.push(open);
    }
    const flagged = this.flagCols.length;
    if (flagged) {
      const count = document.createElement("span");
      count.textContent = `${flagged} flagged base${flagged === 1 ? "" : "s"}`;
      badges.push(count);
    }
    this.flagsEl.replaceChildren(...badges);
    this.nextFlagBtn.hidden = !flagged;

    if (this.sel) {
      const [a, b] = this.sel;
      let total = 0;
      let counted = 0;
      for (let col = a; col <= b; col += 1) {
        if (read.quality[col] !== MISSING_QUALITY) {
          total += read.quality[col];
          counted += 1;
        }
      }
      const meanQ =
        counted && read.hasQuality
          ? ` · mean Q${Math.round(total / counted)}`
          : "";
      this.selEl.textContent =
        a === b
          ? this.describeColumn(a)
          : `Bases ${read.baseIndex[a] + 1}–${read.baseIndex[b] + 1} · ${b - a + 1} bp${meanQ}`;
    } else {
      this.selEl.textContent = "";
    }

    const kept = this.keep.end - this.keep.start;
    const keptText =
      kept > 0
        ? `kept ${this.keep.start + 1}–${this.keep.end} (${kept} bp) · trimmed ${this.keep.start} left, ${read.sequenceLength - this.keep.end} right`
        : "nothing kept";
    this.keepEl.textContent = `${read.sequenceLength} bp read · ${keptText}${this.pending ? " · applying…" : ""}`;
    // Only once there is something to undo, as in the record view.
    this.undoBtn.hidden = !this.ui.can_undo;
    this.updateCopyButtons();
  }

  // The Sequence tab's copy buttons copy the selection when there is one.
  updateCopyButtons() {
    const read = this.read;
    const sel = this.sel;
    if (sel) {
      const [a, b] = sel;
      const range = `${read.baseIndex[a] + 1}–${read.baseIndex[b] + 1}`;
      this.setButtonLabel(this.copyKeptBtn, `Copy ${b - a + 1} bp`);
      this.copyKeptBtn.title = `Copy bases ${range}`;
      this.copyFastaBtn.title = `Copy bases ${range} as FASTA`;
    } else {
      this.setButtonLabel(this.copyKeptBtn, "Copy kept sequence");
      this.copyKeptBtn.title = "Copy the kept bases";
      this.copyFastaBtn.title = "Copy the kept bases as FASTA";
    }
  }

  // A label that a "Copied" flash (flashButton) puts back as it is now.
  setButtonLabel(button, label) {
    if (button.dataset.label !== undefined) button.dataset.label = label;
    else button.textContent = label;
  }

  // What the copy buttons copy: the selection, else the kept bases, with a
  // FASTA header naming the read and, for a selection, its bases.
  copySource() {
    const read = this.read;
    if (this.sel) {
      const [a, b] = this.sel;
      return {
        bases: read.bases.slice(a, b + 1),
        header: `${read.name} ${read.baseIndex[a] + 1}-${read.baseIndex[b] + 1}`,
        empty: "Nothing selected",
      };
    }
    return {
      bases: this.keptBases(),
      header: read.name,
      empty: "Nothing kept",
    };
  }

  describeColumn(col) {
    const read = this.read;
    const index = read.baseIndex[col];
    const q = read.quality[col];
    const parts = [`${read.bases[col]}`, `base ${index + 1}`];
    if (q !== MISSING_QUALITY && read.hasQuality) parts.push(`Q${q}`);
    const second = read.secondBase[col];
    if (read.mixed[col] === 1 && second && second !== " ") {
      parts.push(`second peak ${second} at ${read.secondRatio[col]}%`);
    } else if (read.mixed[col] === 1) {
      parts.push("mixed call");
    }
    const edit = read.edits?.byCol.get(col);
    if (edit?.kind === "changed") {
      const wasQuality =
        edit.wasQuality != null && read.hasQuality
          ? ` Q${edit.wasQuality}`
          : "";
      parts.push(`you changed it, was ${edit.was}${wasQuality}`);
    } else if (edit?.kind === "added") {
      parts.push("you added it");
    }
    return parts.join(" · ");
  }

  hoverText(col) {
    const read = this.read;
    const index = read.baseIndex[col];
    let status = "kept";
    if (index < read.trim.quality_start || index >= read.trim.quality_end)
      status = "removed by quality trimming";
    else if (index < this.keep.start || index >= this.keep.end)
      status = "removed by fixed trim";
    return `${this.describeColumn(col)} · ${status}`;
  }

  showTip(x, text) {
    this.tip.textContent = text;
    const width = this.canvas.clientWidth;
    this.tip.style.left = `${clamp(x + 14, 4, Math.max(4, width - this.tip.offsetWidth - 4))}px`;
    this.tip.style.visibility = "visible";
  }

  hideTip() {
    this.tip.style.visibility = "hidden";
  }

  showToast(message, { undo = true } = {}) {
    clearTimeout(this.toastTimer);
    this.toast.replaceChildren();
    const text = document.createElement("span");
    text.textContent = message;
    this.toast.appendChild(text);
    if (undo && this.ui.can_undo) {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "abi-tv-toast-undo";
      button.textContent = "Undo";
      button.addEventListener("click", () => this.history("undo"));
      const hint = document.createElement("kbd");
      hint.textContent = "Ctrl+Z";
      this.toast.append(button, hint);
    }
    this.toast.hidden = false;
    // What it covers in the status line steps aside, so none peeks out.
    this.toast.parentElement.classList.add("abi-tv-toasting");
    this.toastTimer = setTimeout(() => this.hideToast(), TOAST_MS);
  }

  hideToast() {
    clearTimeout(this.toastTimer);
    this.toast.hidden = true;
    this.toast.parentElement.classList.remove("abi-tv-toasting");
  }

  flashButton(button, text) {
    const original = button.dataset.label ?? button.textContent;
    button.dataset.label = original;
    button.textContent = text;
    setTimeout(() => {
      button.textContent = button.dataset.label;
      delete button.dataset.label;
    }, 1300);
  }

  // ---- copying --------------------------------------------------------------

  keptBases() {
    const { left, right } = this.keepColumns();
    return this.read.bases.slice(left, right);
  }

  async copyWithFeedback(text, button, emptyMessage) {
    if (!text) {
      if (button) this.flashButton(button, emptyMessage || "Nothing to copy");
      return;
    }
    const copied = await copyText(text);
    if (button) this.flashButton(button, copied ? "Copied" : "Copy failed");
    else
      this.showToast(copied ? `Copied ${text.length} bp` : "Copy failed", {
        undo: false,
      });
  }

  // ---- trimming and history -------------------------------------------------

  dragTrim(handle, x) {
    const read = this.read;
    const keep = this.keepColumns();
    const wanted = Math.round((x + this.scrollX) / prefs.cellWidth);
    let column;
    let limited = false;
    if (handle === "left") {
      column = clamp(wanted, keep.qualityLeft, keep.right - 1);
      limited = wanted < keep.qualityLeft;
      this.keep = { start: indexForColumn(read, column), end: this.keep.end };
    } else {
      column = clamp(wanted, keep.left + 1, keep.qualityRight);
      limited = wanted > keep.qualityRight;
      this.keep = { start: this.keep.start, end: indexForColumn(read, column) };
    }
    if (limited) {
      this.showTip(
        x,
        "Quality trimming ends here — turn it off under Modify trimming to keep more",
      );
    } else {
      const kept = this.keep.end - this.keep.start;
      this.showTip(
        x,
        `Keep ${this.keep.start + 1}–${this.keep.end} (${kept} bp)`,
      );
    }
    this.computeFlags();
    this.styleSequence();
    this.updateStatus();
  }

  // Ask Python to keep display bases [start, end); the new trim comes back
  // in the next payload (or the same payload again if nothing changed).
  requestKeep(start, end) {
    this.keep = { start, end };
    this.computeFlags();
    this.styleSequence();
    this.commitTrim();
    this.requestDraw();
  }

  commitTrim() {
    const read = this.read;
    if (
      this.keep.start === read.trim.keep_start &&
      this.keep.end === read.trim.keep_end
    ) {
      this.updateStatus();
      return;
    }
    if (!this.setTrigger) return;
    const kept = this.keep.end - this.keep.start;
    this.pending = true;
    this.pendingLabel = `Kept ${this.keep.start + 1}–${this.keep.end} (${kept} bp)`;
    this.updateStatus();
    clearTimeout(this.pendingTimer);
    this.pendingTimer = setTimeout(() => {
      if (this.pending) this.resetKeep();
    }, 10000);
    this.setTrigger("trim", {
      record: read.record,
      orientation: read.orientation,
      keep_start: this.keep.start,
      keep_end: this.keep.end,
    });
  }

  history(action) {
    if (!this.setTrigger || !this.read) return;
    if (action === "undo" && !this.ui.can_undo) return;
    if (action === "redo" && !this.ui.can_redo) return;
    this.hideToast();
    this.pendingLabel = null;
    this.setTrigger("history", { action, at: Date.now() });
  }

  navigate(delta) {
    if (!this.setTrigger) return;
    this.setTrigger("navigate", { delta, at: Date.now() });
  }

  // ---- base menu ------------------------------------------------------------

  // The menu for a base (col), or for the selected bases when col is inside
  // them or onSelection (a right-click beside the text's bases). hint adds a
  // last line about Shift + right-click.
  // x: where in the trace the menu was asked for (canvas pixels), if there.
  openMenu(
    col,
    clientX,
    clientY,
    { onSelection = false, hint = false, x = null } = {},
  ) {
    const read = this.read;
    if (!read || col < 0 || col >= read.n) return;
    this.hideTip();
    const sel = this.sel && this.sel[1] > this.sel[0] ? this.sel : null;
    if (sel && (onSelection || (col >= sel[0] && col <= sel[1]))) {
      this.openSelectionMenu(clientX, clientY, hint);
      return;
    }
    const index = read.baseIndex[col];
    const keep = this.keep;
    const inQualityWindow =
      index >= read.trim.quality_start && index < read.trim.quality_end;
    const outsideNote = read.trim.quality_trimmed
      ? "removed by quality trimming"
      : "outside the read";
    const items = [];

    const header = document.createElement("div");
    header.className = "abi-tv-menu-head";
    header.textContent = this.describeColumn(col);
    items.push(header);

    const add = (label, note, action, disabled = false) =>
      items.push(this.menuItem(label, note, action, disabled));
    const divider = () => {
      const rule = document.createElement("div");
      rule.className = "abi-tv-menu-rule";
      items.push(rule);
    };

    if (this.canEditCalls()) {
      add("Edit this call…", `${EDIT_KEY}+click`, () =>
        this.openCallEditor(col, clientX, clientY),
      );
      // Off the call's own peak in the trace: a call can go there.
      const target = x == null ? null : this.editTargetAt(x);
      if (target?.kind === "add")
        add(
          target.peak ? "Add a call at this peak…" : "Add a call here…",
          `${EDIT_KEY}+click`,
          () =>
            this.openAddEditor(target.col, target.position, clientX, clientY, {
              peak: target.peak,
            }),
        );
      divider();
    }

    const canTrimBefore = inQualityWindow && index < keep.end;
    add(
      "Trim before this base",
      canTrimBefore ? `keeps ${index + 1}–${keep.end}` : outsideNote,
      () => this.requestKeep(index, keep.end),
      !canTrimBefore || index === keep.start,
    );
    const canTrimAfter = inQualityWindow && index >= keep.start;
    add(
      "Trim after this base",
      canTrimAfter ? `keeps ${keep.start + 1}–${index + 1}` : outsideNote,
      () => this.requestKeep(keep.start, index + 1),
      !canTrimAfter || index + 1 === keep.end,
    );
    divider();

    const keepCols = this.keepColumns();
    const inKept = index >= keep.start && index < keep.end;
    const lastCol = inKept ? keepCols.right - 1 : read.n - 1;
    const firstCol = inKept ? keepCols.left : 0;
    add(
      inKept ? "Copy from here to the end" : "Copy from here to the read end",
      `${index + 1}–${read.baseIndex[lastCol] + 1} · ${lastCol - col + 1} bp`,
      () => this.copyWithFeedback(read.bases.slice(col, lastCol + 1), null),
    );
    add(
      inKept
        ? "Copy from the start to here"
        : "Copy from the read start to here",
      `${read.baseIndex[firstCol] + 1}–${index + 1} · ${col - firstCol + 1} bp`,
      () => this.copyWithFeedback(read.bases.slice(firstCol, col + 1), null),
    );
    if (this.sel) {
      // Outside the selected bases: grow them to this one.
      const [a, b] = this.sel;
      const from = Math.min(a, col);
      const to = Math.max(b, col);
      divider();
      add(
        "Extend the selection to here",
        `${read.baseIndex[from] + 1}–${read.baseIndex[to] + 1} · ${to - from + 1} bp`,
        () => this.selectColumns(col < a ? b : a, col),
      );
    }
    this.showMenu(items, clientX, clientY, col, hint);
  }

  // The selected bases' menu: copy them, or keep only them.
  openSelectionMenu(clientX, clientY, hint) {
    const read = this.read;
    const [a, b] = this.sel;
    const first = read.baseIndex[a];
    const last = read.baseIndex[b];
    const items = [];
    const header = document.createElement("div");
    header.className = "abi-tv-menu-head";
    header.textContent = `Bases ${first + 1}–${last + 1} · ${b - a + 1} bp selected`;
    items.push(header);
    const add = (label, note, action, disabled = false) =>
      items.push(this.menuItem(label, note, action, disabled));
    const bases = read.bases.slice(a, b + 1);
    add("Copy selection", `${b - a + 1} bp`, () =>
      this.copyWithFeedback(bases, null),
    );
    add("Copy reverse complement", "5′→3′ on the other strand", () =>
      this.copyWithFeedback(reverseComplement(bases), null),
    );
    const rule = document.createElement("div");
    rule.className = "abi-tv-menu-rule";
    items.push(rule);
    // Fixed trims apply inside the quality-trim window, so the kept bases
    // are the selection's part inside it.
    const start = Math.max(first, read.trim.quality_start);
    const end = Math.min(last + 1, read.trim.quality_end);
    const clipped = start !== first || end !== last + 1;
    const same = start === this.keep.start && end === this.keep.end;
    add(
      "Keep only these bases",
      start >= end
        ? read.trim.quality_trimmed
          ? "removed by quality trimming"
          : "outside the read"
        : same
          ? "already kept"
          : `keeps ${start + 1}–${end}${clipped ? " (inside the quality-trim window)" : ""}`,
      () => this.requestKeep(start, end),
      start >= end || same,
    );
    add("Clear selection", "Esc", () => this.clearSelection());
    this.showMenu(items, clientX, clientY, a, hint);
  }

  menuItem(label, note, action, disabled = false) {
    const item = document.createElement("button");
    item.type = "button";
    item.className = "abi-tv-menu-item";
    item.setAttribute("role", "menuitem");
    item.disabled = disabled;
    const name = document.createElement("span");
    name.textContent = label;
    const detail = document.createElement("span");
    detail.className = "abi-tv-menu-note";
    detail.textContent = note;
    item.append(name, detail);
    item.addEventListener("click", () => {
      this.closeMenu();
      action();
    });
    return item;
  }

  // editor: the call editor's state, when this menu is the call editor
  // (typing a letter then applies it).
  showMenu(items, clientX, clientY, col, hint, editor = null) {
    this.editor = editor;
    this.menu.classList.toggle("abi-tv-editor", Boolean(editor));
    if (hint) {
      const line = document.createElement("div");
      line.className = "abi-tv-menu-hint";
      line.textContent = "Shift + right-click: the browser's menu";
      items.push(line);
    }
    this.menu.replaceChildren(...items);
    this.menu.hidden = false;
    const rootBox = this.root.getBoundingClientRect();
    const menuBox = this.menu.getBoundingClientRect();
    const left = clamp(
      clientX - rootBox.left + 6,
      4,
      Math.max(4, rootBox.width - menuBox.width - 4),
    );
    let top = clientY - rootBox.top + 6;
    // Near the bottom (the sequence text), open upwards.
    if (top + menuBox.height > rootBox.height - 4)
      top = clientY - rootBox.top - menuBox.height - 6;
    top = Math.max(4, top);
    this.menu.style.left = `${left}px`;
    this.menu.style.top = `${top}px`;
    this.menuCol = col;
    // The call editor focuses what the trace suggests, if anything, so Enter
    // takes it; else itself, so no letter looks chosen. Letters are typed.
    const focus = editor
      ? this.menu.querySelector(".abi-tv-suggest") || this.menu
      : this.menu.querySelector("button:not(:disabled)");
    focus?.focus({ preventScroll: true });
  }

  closeMenu() {
    this.editor = null;
    if (this.menu.hidden) return;
    this.menu.hidden = true;
    this.menu.replaceChildren();
  }

  // ---- call editing ---------------------------------------------------------

  canEditCalls() {
    return Boolean(
      this.setTrigger && this.ui.can_edit_calls && this.read?.edits.editable,
    );
  }

  // Screen x of trace sample s, drawn in column col.
  sampleX(col, sample) {
    const read = this.read;
    const cw = prefs.cellWidth;
    const width = read.right[col] - read.left[col];
    const u = width > 0 ? (sample - read.left[col]) / width : 0.5;
    return (col + u) * cw - this.scrollX;
  }

  // A removed call's mark within a few pixels of x, or null.
  removedNear(x) {
    const read = this.read;
    const reach = Math.max(4, prefs.cellWidth * 0.3);
    let best = null;
    for (const mark of read.edits.removed) {
      const distance = Math.abs(this.sampleX(mark.col, mark.position) - x);
      if (distance <= reach && (!best || distance < best.distance))
        best = { mark, distance };
    }
    return best?.mark || null;
  }

  // What an edit click at x would edit: a removed call's mark, the call of
  // the column, or a peak in it that has no call of its own.
  editTargetAt(x) {
    const read = this.read;
    const col = this.columnAt(x);
    if (!read || col < 0 || col >= read.n) return null;
    const removed = this.removedNear(x);
    if (removed) return { kind: "removed", col, mark: removed };
    const a = read.left[col];
    const b = read.right[col];
    const peak = read.peak[col];
    if (!(b > a)) return { kind: "call", col };
    const width = b - a;
    const sample = a + ((x + this.scrollX) / prefs.cellWidth - col) * width;
    if (Math.abs(sample - peak) <= width * 0.3) return { kind: "call", col };
    const gap = Math.max(2, width * 0.2);
    const found =
      sample < peak
        ? localPeak(read, a, peak - gap)
        : localPeak(read, peak + gap, b);
    const reference = read.localScale?.[col] || read.signalScale;
    if (found && found.height >= reference * 0.12)
      return { kind: "add", col, position: found.position, peak: true };
    // No clear peak there (a shoulder, or peaks run together): a call can
    // still go where the click was.
    return {
      kind: "add",
      col,
      position: clamp(Math.round(sample), 0, traceLengthOf(read) - 1),
      peak: false,
    };
  }

  // Where a call between col and its neighbour on side (-1 before, 1 after)
  // would go: the tallest peak in the gap, else the gap's middle. Null if
  // there is no room.
  gapPosition(col, side) {
    const read = this.read;
    const here = read.peak[col];
    const next = col + side;
    const width = Math.max(4, read.right[col] - read.left[col]);
    const there =
      next >= 0 && next < read.n ? read.peak[next] : here + side * width;
    const lo = Math.max(0, Math.min(here, there));
    const hi = Math.min(traceLengthOf(read) - 1, Math.max(here, there));
    if (hi - lo < 2) return null;
    const margin = Math.max(1, (hi - lo) * 0.15);
    const found = localPeak(read, lo + margin, hi - margin);
    const position = found ? found.position : Math.round((lo + hi) / 2);
    return position > lo && position < hi
      ? { position, peak: Boolean(found) }
      : null;
  }

  // The tooltip while the edit key is held: what a click would do.
  editTipAt(x) {
    const target = this.editTargetAt(x);
    if (!target) return "";
    if (target.kind === "removed")
      return `Removed ${target.mark.base} · click to put it back`;
    if (target.kind === "add")
      return `${target.peak ? "A peak with no call" : "No call here"} (${this.betweenText(target.col, target.position)}) · click to add one`;
    return `${this.describeColumn(target.col)} · click to change or remove it`;
  }

  openEditorAt(x, clientX, clientY) {
    if (!this.canEditCalls()) return;
    const target = this.editTargetAt(x);
    if (!target) return;
    if (target.kind === "removed")
      this.openRemovedEditor(target.mark, clientX, clientY);
    else if (target.kind === "add")
      this.openAddEditor(target.col, target.position, clientX, clientY, {
        peak: target.peak,
      });
    else this.openCallEditor(target.col, clientX, clientY);
  }

  // Where a sample sits among the calls, in words.
  betweenText(col, position) {
    const read = this.read;
    const left = position < read.peak[col] ? col - 1 : col;
    if (left < 0) return `before base ${read.baseIndex[0] + 1}`;
    if (left >= read.n - 1)
      return `after base ${read.baseIndex[read.n - 1] + 1}`;
    return `between bases ${read.baseIndex[left] + 1} and ${read.baseIndex[left + 1] + 1}`;
  }

  suggestItem(label, note, action) {
    const item = this.menuItem(label, note, action);
    item.classList.add("abi-tv-suggest");
    return item;
  }

  menuHead(text) {
    const header = document.createElement("div");
    header.className = "abi-tv-menu-head";
    header.textContent = text;
    return header;
  }

  menuLabel(text) {
    const label = document.createElement("div");
    label.className = "abi-tv-menu-label";
    label.textContent = text;
    return label;
  }

  menuRule() {
    const rule = document.createElement("div");
    rule.className = "abi-tv-menu-rule";
    return rule;
  }

  menuHint(text) {
    const line = document.createElement("div");
    line.className = "abi-tv-menu-hint";
    line.textContent = text;
    return line;
  }

  // One button per base; current (if any) is the call as it stands.
  letterRow(current, apply) {
    const row = document.createElement("div");
    row.className = "abi-tv-letters";
    row.setAttribute("role", "group");
    for (const letter of "ACGTN") {
      const button = document.createElement("button");
      button.type = "button";
      button.className = `abi-tv-letter abi-tv-letter-${letter}`;
      button.textContent = letter;
      const isCurrent = letter === current;
      button.disabled = isCurrent;
      button.setAttribute("aria-pressed", String(isCurrent));
      button.title = isCurrent ? "The call now" : `Call it ${letter}`;
      button.addEventListener("click", () => {
        this.closeMenu();
        apply(letter);
      });
      row.appendChild(button);
    }
    return row;
  }

  // What the trace supports at sample position, other than skip: the
  // tallest peak, and with a second peak at 20% or more, the IUPAC code for
  // both and the second peak alone.
  suggestedCalls(position, skip, peak = true) {
    const [first, second] = channelsAt(this.read, position);
    const out = [];
    if (!first || first.height <= 0) return out;
    out.push([
      first.base,
      peak ? "the tallest peak" : "the tallest channel here",
    ]);
    const ratio = Math.round((second.height / first.height) * 100);
    if (ratio >= 20) {
      const code = iupacFor(first.base, second.base);
      if (code)
        out.push([code, `both peaks, ${first.base} and ${second.base}`]);
      out.push([second.base, `the second peak, at ${ratio}%`]);
    }
    return out.filter(([letter]) => letter !== skip);
  }

  // Change, remove or restore one call.
  openCallEditor(col, clientX, clientY) {
    const read = this.read;
    if (!this.canEditCalls() || col < 0 || col >= read.n) return;
    this.hideTip();
    this.selectColumns(col, col, false);
    const base = read.bases[col];
    const index = read.baseIndex[col];
    const number = index + 1;
    const edit = read.edits.byCol.get(col);
    const sample = read.peak[col];
    const set = (letter) =>
      this.requestCall(
        "set",
        { index, base: letter },
        {
          label: `Base ${number}: ${base} → ${letter}`,
          sample,
          select: true,
        },
      );
    const items = [
      this.menuHead(this.describeColumn(col)),
      this.menuLabel("Change the call to"),
      this.letterRow(base, set),
    ];
    for (const [letter, note] of this.suggestedCalls(sample, base))
      items.push(
        this.suggestItem(`Call it ${letter}`, note, () => set(letter)),
      );
    items.push(this.menuRule());
    items.push(
      this.menuItem(
        edit?.kind === "added"
          ? "Remove the call you added"
          : "Remove this call",
        "Delete",
        () => this.removeCall(col),
      ),
    );
    for (const [side, words] of [
      [-1, "before"],
      [1, "after"],
    ]) {
      const gap = this.gapPosition(col, side);
      items.push(
        this.menuItem(
          `Add a call ${words} this one…`,
          gap ? this.betweenText(col, gap.position) : "no room",
          () =>
            this.openAddEditor(col, gap.position, clientX, clientY, {
              peak: gap.peak,
            }),
          !gap,
        ),
      );
    }
    if (edit?.kind === "changed") {
      const was = edit.was;
      items.push(
        this.menuItem(
          `Back to ${was}`,
          edit.wasQuality != null && read.hasQuality
            ? `the base caller's call, Q${edit.wasQuality}`
            : "the base caller's call",
          () =>
            this.requestCall(
              "restore",
              { index },
              { label: `Base ${number} back to ${was}`, sample, select: true },
            ),
        ),
      );
    }
    items.push(
      this.menuHint(
        "Type a letter to change the call: A, C, G, T, N or an IUPAC code. " +
          `A call you change gets Q${read.edits.checkedQuality}. Esc closes.`,
      ),
    );
    this.showMenu(items, clientX, clientY, col, false, {
      kind: "call",
      col,
      apply: set,
    });
  }

  removeCall(col) {
    const read = this.read;
    const index = read.baseIndex[col];
    const edit = read.edits.byCol.get(col);
    this.requestCall(
      "remove",
      { index },
      {
        label:
          edit?.kind === "added"
            ? `Removed the ${read.bases[col]} you added`
            : `Removed ${read.bases[col]} at base ${index + 1}`,
        sample: read.peak[col],
        select: false,
      },
    );
  }

  // Add a call at a peak that has none.
  // peak: whether a peak is there (else the call goes where you clicked).
  openAddEditor(col, position, clientX, clientY, { peak = true } = {}) {
    const read = this.read;
    if (!this.canEditCalls()) return;
    this.hideTip();
    const where = this.betweenText(col, position);
    const add = (letter) =>
      this.requestCall(
        "add",
        { position, base: letter },
        { label: `Added ${letter} ${where}`, sample: position, select: true },
      );
    const items = [
      this.menuHead(
        `${peak ? "A peak with no call" : "No clear peak here"} · ${where}`,
      ),
    ];
    for (const [letter, note] of this.suggestedCalls(position, null, peak))
      items.push(
        this.suggestItem(`Add ${letter} here`, note, () => add(letter)),
      );
    items.push(this.menuLabel("Or add"), this.letterRow(null, add));
    items.push(this.menuRule());
    items.push(
      this.menuItem(
        `Edit base ${read.baseIndex[col] + 1}'s call instead`,
        read.bases[col],
        () => this.openCallEditor(col, clientX, clientY),
      ),
    );
    items.push(
      this.menuHint(
        "Type a letter to add that call. " +
          `A call you add gets Q${read.edits.checkedQuality}. Esc closes.`,
      ),
    );
    this.showMenu(items, clientX, clientY, col, false, {
      kind: "add",
      col,
      apply: add,
    });
  }

  // Put back a call you removed, or add another there.
  openRemovedEditor(mark, clientX, clientY) {
    const read = this.read;
    if (!this.canEditCalls()) return;
    this.hideTip();
    const where = this.betweenText(mark.col, mark.position);
    const add = (letter) =>
      this.requestCall(
        "add",
        { position: mark.position, base: letter },
        {
          label: `Added ${letter} ${where}`,
          sample: mark.position,
          select: true,
        },
      );
    const quality =
      mark.quality != null && read.hasQuality ? ` · Q${mark.quality}` : "";
    const items = [
      this.menuHead(`Removed ${mark.base}${quality} · ${where}`),
      this.suggestItem(`Put back ${mark.base}`, "the base caller's call", () =>
        this.requestCall(
          "restore_removed",
          { source: mark.source },
          {
            label: `Put back ${mark.base} ${where}`,
            sample: mark.position,
            select: true,
          },
        ),
      ),
      this.menuLabel("Or add another base here"),
      this.letterRow(null, add),
      this.menuHint("Type a letter to add that call instead. Esc closes."),
    ];
    this.showMenu(items, clientX, clientY, mark.col, false, {
      kind: "removed",
      col: mark.col,
      apply: add,
    });
  }

  // Ask Python to make one call edit; the read comes back in the next
  // payload. focus.sample is the trace sample to keep in place on screen.
  requestCall(action, fields, { label, sample, select }) {
    const read = this.read;
    if (!this.canEditCalls()) return;
    this.closeMenu();
    this.callPending = true;
    this.pendingLabel = label;
    this.editFocus =
      sample == null
        ? null
        : {
            sample,
            screenX: this.sampleX(columnForSample(read, sample), sample),
            select,
          };
    this.setTrigger("call", {
      record: read.record,
      orientation: read.orientation,
      action,
      ...fields,
      at: Date.now(),
    });
  }

  // After a call edit: the edited call stays where it was on screen and is
  // selected (after a removal, nothing is).
  keepEditInPlace(focus) {
    const read = this.read;
    if (!focus || !read.n) return;
    const col = columnForSample(read, focus.sample);
    if (Number.isFinite(focus.screenX)) {
      const cw = prefs.cellWidth;
      const width = read.right[col] - read.left[col];
      const u =
        width > 0 ? clamp((focus.sample - read.left[col]) / width, 0, 1) : 0.5;
      this.scrollX = Math.max(0, (col + u) * cw - focus.screenX);
    }
    if (focus.select) {
      this.sel = [col, col];
      this.selAnchor = col;
    } else {
      this.sel = null;
    }
  }

  stepEdit(direction) {
    this.stepColumns(this.read.edits.cols, direction);
  }

  // ---- events -------------------------------------------------------------

  bindEvents() {
    const canvas = this.canvas;

    this.listen(canvas, "mousedown", (event) => event.preventDefault());
    this.listen(canvas, "pointerdown", (event) => {
      if (!this.read || event.button > 0) return;
      this.closeMenu();
      canvas.focus({ preventScroll: true });
      const handle = this.handleAt(event.offsetX);
      this.drag = {
        mode: handle || "pan",
        startX: event.clientX,
        startScroll: this.scrollX,
        moved: false,
        shift: event.shiftKey,
        edit: !handle && isEditClick(event) && this.canEditCalls(),
      };
      canvas.setPointerCapture(event.pointerId);
      this.hideTip();
    });
    this.listen(canvas, "pointermove", (event) => {
      if (!this.read) return;
      const x = event.offsetX;
      if (this.drag) {
        const dx = event.clientX - this.drag.startX;
        if (Math.abs(dx) > 3) this.drag.moved = true;
        if (this.drag.mode === "pan") {
          this.scrollX = this.drag.startScroll - dx;
          canvas.style.cursor = "grabbing";
        } else if (this.drag.moved) {
          this.dragTrim(this.drag.mode, x);
        }
        this.requestDraw();
        return;
      }
      const editing = isEditClick(event) && this.canEditCalls();
      canvas.style.cursor = this.handleAt(x)
        ? "ew-resize"
        : editing
          ? "cell"
          : "grab";
      const col = this.columnAt(x);
      this.hover = col >= 0 && col < this.read.n ? col : -1;
      const removed =
        this.hover >= 0 && !editing && this.read.edits.removed.length
          ? this.removedNear(x)
          : null;
      if (this.hover >= 0 && this.menu.hidden)
        this.showTip(
          x,
          editing
            ? this.editTipAt(x)
            : removed
              ? `Removed ${removed.base} · ${EDIT_KEY}+click to put it back`
              : this.hoverText(this.hover),
        );
      else this.hideTip();
      this.requestDraw();
    });
    const endDrag = (event) => {
      const drag = this.drag;
      this.drag = null;
      canvas.style.cursor = "grab";
      if (!drag || !this.read) return;
      if (drag.mode === "pan" && !drag.moved && event.type === "pointerup") {
        const col = this.columnAt(event.offsetX);
        if (drag.edit) {
          this.openEditorAt(event.offsetX, event.clientX, event.clientY);
        } else if (col >= 0 && col < this.read.n) {
          if (drag.shift && this.sel)
            this.selectColumns(this.selAnchor ?? this.sel[0], col, false);
          else this.selectColumns(col, col, false);
        }
      } else if (drag.mode !== "pan") {
        this.hideTip();
        this.commitTrim();
      }
      this.requestDraw();
    };
    this.listen(canvas, "pointerup", endDrag);
    this.listen(canvas, "pointercancel", endDrag);
    this.listen(canvas, "pointerleave", () => {
      if (this.drag) return;
      this.hover = -1;
      this.hideTip();
      this.requestDraw();
    });
    // Right-click: the base's menu, or the selection's. Shift + right-click
    // gives the browser's own.
    this.listen(canvas, "contextmenu", (event) => {
      if (!this.read || event.shiftKey) return;
      event.preventDefault();
      this.openMenu(
        this.columnAt(event.offsetX),
        event.clientX,
        event.clientY,
        {
          hint: true,
          x: event.offsetX,
        },
      );
    });
    // In the text: anywhere in its pane but the legend, so the gaps between
    // groups, the line numbers and the space between lines get the viewer's
    // menu too. Beside the bases, a selection keeps its menu.
    this.listen(this.seqPanel, "contextmenu", (event) => {
      if (!this.read || event.shiftKey) return;
      if (event.target.closest?.(".abi-tv-legend")) return;
      const span = event.target.closest?.("span[data-col]");
      const col = span
        ? Number(span.dataset.col)
        : this.columnAtPoint(event.clientX, event.clientY);
      if (col < 0) return;
      event.preventDefault();
      this.openMenu(col, event.clientX, event.clientY, {
        onSelection: !span,
        hint: true,
      });
    });
    // Selecting in the text: a press picks the base under (or nearest) the
    // pointer, a drag extends to wherever the pointer is, Shift extends the
    // selection. The browser's own text selection is not used: it lost the
    // selection when a drag ended between lines or past the text.
    this.listen(this.seqEl, "mousedown", (event) => {
      if (this.read && event.button !== 1) event.preventDefault();
    });
    this.listen(this.seqEl, "pointerdown", (event) => {
      if (!this.read || event.button !== 0) return;
      if (event.pointerType === "touch" || (IS_MAC && event.ctrlKey)) return;
      const col = this.columnAtPoint(event.clientX, event.clientY);
      if (col < 0) return;
      this.closeMenu();
      if (isEditClick(event) && this.canEditCalls()) {
        // The editor opens on release: this press would close it.
        const span = event.target.closest?.("span[data-col]");
        if (span) {
          this.textEdit = {
            pointerId: event.pointerId,
            col: Number(span.dataset.col),
          };
          return;
        }
      }
      const anchor =
        event.shiftKey && this.sel ? (this.selAnchor ?? this.sel[0]) : col;
      this.textDrag = {
        pointerId: event.pointerId,
        anchor,
        x: event.clientX,
        y: event.clientY,
      };
      this.seqEl.setPointerCapture(event.pointerId);
      this.selectColumns(anchor, col, false);
      this.ensureVisible(col, col);
      // The arrow keys then move or extend it, as in the trace.
      canvas.focus({ preventScroll: true });
    });
    this.listen(this.seqEl, "pointermove", (event) => {
      const drag = this.textDrag;
      if (!drag || event.pointerId !== drag.pointerId) return;
      drag.x = event.clientX;
      drag.y = event.clientY;
      this.textDragTo();
      this.textAutoScroll();
    });
    const endTextDrag = (event) => {
      const edit = this.textEdit;
      if (edit && event.pointerId === edit.pointerId) {
        this.textEdit = null;
        if (event.type === "pointerup")
          this.openCallEditor(edit.col, event.clientX, event.clientY);
        return;
      }
      if (!this.textDrag || event.pointerId !== this.textDrag.pointerId) return;
      this.textDrag = null;
      cancelAnimationFrame(this.textScrollFrame);
      this.textScrollFrame = 0;
    };
    this.listen(this.seqEl, "pointerup", endTextDrag);
    this.listen(this.seqEl, "pointercancel", endTextDrag);
    this.listen(
      canvas,
      "wheel",
      (event) => {
        if (!this.read) return;
        if (event.ctrlKey || event.altKey) {
          event.preventDefault();
          this.closeMenu();
          this.setCellWidth(
            prefs.cellWidth * Math.exp(-event.deltaY * 0.003),
            event.offsetX,
          );
        } else if (
          event.shiftKey ||
          Math.abs(event.deltaX) > Math.abs(event.deltaY)
        ) {
          event.preventDefault();
          this.closeMenu();
          this.scrollX += event.shiftKey ? event.deltaY : event.deltaX;
          this.requestDraw();
        }
      },
      { passive: false },
    );
    this.listen(canvas, "keydown", (event) => {
      if (!this.read) return;
      if (
        event.key === "ContextMenu" ||
        (event.shiftKey && event.key === "F10")
      ) {
        // The menu for the selection, or the base in the middle of the view.
        event.preventDefault();
        const box = canvas.getBoundingClientRect();
        const col = this.sel
          ? this.sel[0]
          : clamp(this.columnAt(canvas.clientWidth / 2), 0, this.read.n - 1);
        const x = clamp(
          col * prefs.cellWidth - this.scrollX,
          8,
          canvas.clientWidth - 8,
        );
        this.openMenu(col, box.left + x, box.top + 24);
        return;
      }
      if (
        event.key === "Enter" &&
        this.sel &&
        this.sel[0] === this.sel[1] &&
        this.canEditCalls()
      ) {
        // The call editor for the selected base.
        event.preventDefault();
        const box = canvas.getBoundingClientRect();
        const x = clamp(
          (this.sel[0] + 0.5) * prefs.cellWidth - this.scrollX,
          8,
          canvas.clientWidth - 8,
        );
        this.openCallEditor(this.sel[0], box.left + x, box.top + 24);
        return;
      }
      if (event.key !== "ArrowLeft" && event.key !== "ArrowRight") return;
      event.preventDefault();
      event.stopPropagation();
      const delta = event.key === "ArrowLeft" ? -1 : 1;
      if (!this.sel) {
        const col = clamp(
          this.columnAt(this.canvas.clientWidth / 2),
          0,
          this.read.n - 1,
        );
        this.selectColumns(col, col);
      } else if (event.shiftKey) {
        const anchor = this.selAnchor ?? this.sel[0];
        const moving = anchor === this.sel[0] ? this.sel[1] : this.sel[0];
        this.selectColumns(anchor, clamp(moving + delta, 0, this.read.n - 1));
      } else {
        const col = clamp(
          (delta < 0 ? this.sel[0] : this.sel[1]) + delta,
          0,
          this.read.n - 1,
        );
        this.selectColumns(col, col);
      }
    });

    // Page-wide keys, ignored while typing in any field.
    this.listen(document, "keydown", (event) => {
      if (!this.read || !this.root.isConnected) return;
      const target = event.target;
      const typing =
        target instanceof HTMLElement &&
        (target.isContentEditable ||
          /^(INPUT|TEXTAREA|SELECT)$/.test(target.tagName));
      if (event.key === "Escape") {
        if (!this.menu.hidden) {
          this.closeMenu();
          this.canvas.focus({ preventScroll: true });
        } else if (!this.shortcutsEl.hidden) this.toggleShortcuts(false);
        else if (!typing && this.sel) this.clearSelection();
        return;
      }
      if (typing) return;
      // Leave keys alone while a Streamlit dialog or popover has the focus.
      if (
        target instanceof HTMLElement &&
        target.closest('[role="dialog"], [data-baseweb="popover"]')
      )
        return;
      const modifier = event.ctrlKey || event.metaKey;
      const key = event.key.toLowerCase();
      // The call editor: a letter sets the call (or adds it), Delete removes it.
      if (this.editor && !this.menu.hidden && !modifier && !event.altKey) {
        const letter = event.key.length === 1 ? event.key.toUpperCase() : "";
        if (letter && CALL_LETTERS.includes(letter)) {
          event.preventDefault();
          const { kind, col, apply } = this.editor;
          if (kind !== "call" || this.read.bases[col] !== letter) apply(letter);
          else this.closeMenu();
          return;
        }
        if (
          (event.key === "Delete" || event.key === "Backspace") &&
          this.editor.kind === "call"
        ) {
          event.preventDefault();
          this.removeCall(this.editor.col);
          return;
        }
      }
      if (modifier && !event.altKey && (key === "z" || key === "y")) {
        event.preventDefault();
        this.history(key === "y" || event.shiftKey ? "redo" : "undo");
        return;
      }
      if (modifier || event.altKey) return;
      const withinViewer = this.root.contains(target);
      if (event.key === "[" || event.key === "]") {
        event.preventDefault();
        this.navigate(event.key === "[" ? -1 : 1);
      } else if (key === "f") {
        event.preventDefault();
        this.stepFlag(event.shiftKey ? -1 : 1);
      } else if (key === "e" && this.read.edits.cols.length) {
        event.preventDefault();
        this.stepEdit(event.shiftKey ? -1 : 1);
      } else if (event.key === "/") {
        event.preventDefault();
        this.findInput.focus();
        this.findInput.select();
      } else if (event.key === "?") {
        event.preventDefault();
        this.toggleShortcuts();
      } else if (
        withinViewer &&
        (event.key === "Home" || event.key === "End")
      ) {
        event.preventDefault();
        const { left, right } = this.keepColumns();
        const col = clamp(
          event.key === "Home" ? left : right - 1,
          0,
          this.read.n - 1,
        );
        this.selectColumns(col, col);
      }
    });
    this.listen(document, "pointerdown", (event) => {
      if (!this.menu.hidden && !this.menu.contains(event.target))
        this.closeMenu();
      if (
        !this.shortcutsEl.hidden &&
        !this.shortcutsEl.contains(event.target) &&
        event.target !== this.shortcutsBtn
      )
        this.toggleShortcuts(false);
    });

    // Corner grip: wider or narrower bases.
    this.listen(this.grip, "mousedown", (event) => event.preventDefault());
    this.listen(this.grip, "pointerdown", (event) => {
      event.stopPropagation();
      this.gripDrag = {
        x: event.clientX,
        cellWidth: prefs.cellWidth,
        centre: (this.scrollX + this.canvas.clientWidth / 2) / prefs.cellWidth,
      };
      this.grip.setPointerCapture(event.pointerId);
    });
    this.listen(this.grip, "pointermove", (event) => {
      const drag = this.gripDrag;
      if (!drag) return;
      prefs.cellWidth = clamp(
        drag.cellWidth * Math.exp((event.clientX - drag.x) / 150),
        MIN_CELL,
        MAX_CELL,
      );
      this.scrollX =
        drag.centre * prefs.cellWidth - this.canvas.clientWidth / 2;
      this.requestDraw();
    });
    const endGrip = () => {
      const drag = this.gripDrag;
      if (!drag) return;
      this.gripDrag = null;
      savePrefs();
    };
    this.listen(this.grip, "pointerup", endGrip);
    this.listen(this.grip, "pointercancel", endGrip);
    this.listen(this.grip, "dblclick", () => {
      this.setCellWidth(DEFAULT_PREFS.cellWidth);
    });

    // Bottom pane: tabs, hide or show, and the divider above it.
    for (const button of this.tabButtons) {
      this.listen(button, "click", () => this.showTab(button.dataset.tab));
    }
    this.listen(this.collapseBtn, "click", () => {
      prefs.bottomOpen = !prefs.bottomOpen;
      savePrefs();
      this.layoutBottom();
      if (prefs.bottomOpen && this.currentTab() === "sequence")
        this.renderSequence(true);
    });
    this.listen(this.editListEl, "click", (event) => {
      const row = event.target.closest("tr[data-col]");
      if (!row) return;
      const col = Number(row.dataset.col);
      this.selectColumns(col, col);
      this.canvas.focus({ preventScroll: true });
    });
    this.listen(this.flagListEl, "click", (event) => {
      const row = event.target.closest("tr[data-col]");
      if (!row) return;
      const col = Number(row.dataset.col);
      this.selectColumns(col, col);
      this.canvas.focus({ preventScroll: true });
    });
    this.listen(this.dividerEl, "mousedown", (event) => event.preventDefault());
    this.listen(this.dividerEl, "pointerdown", (event) => {
      if (!prefs.bottomOpen) return;
      this.dividerDrag = {
        y: event.clientY,
        height: this.bottomEl.offsetHeight,
      };
      this.dividerEl.setPointerCapture(event.pointerId);
    });
    this.listen(this.dividerEl, "pointermove", (event) => {
      const drag = this.dividerDrag;
      if (!drag) return;
      prefs.bottom = drag.height - (event.clientY - drag.y);
      this.layoutBottom();
      prefs.bottom = this.bottomEl.offsetHeight;
    });
    const endDivider = () => {
      if (!this.dividerDrag) return;
      this.dividerDrag = null;
      savePrefs();
      if (this.currentTab() === "sequence") this.renderSequence(false);
    };
    this.listen(this.dividerEl, "pointerup", endDivider);
    this.listen(this.dividerEl, "pointercancel", endDivider);
    this.listen(this.dividerEl, "dblclick", () => {
      prefs.bottomOpen = !prefs.bottomOpen;
      savePrefs();
      this.layoutBottom();
    });
    this.listen(this.dividerEl, "keydown", (event) => {
      if (event.key !== "ArrowUp" && event.key !== "ArrowDown") return;
      event.preventDefault();
      if (!prefs.bottomOpen) prefs.bottomOpen = true;
      const step = event.key === "ArrowUp" ? 24 : -24;
      prefs.bottom = this.bottomEl.offsetHeight + step;
      this.layoutBottom();
      prefs.bottom = this.bottomEl.offsetHeight;
      savePrefs();
    });

    // Peak-height rail.
    this.listen(this.gainInput, "input", () =>
      this.setGain(2 ** Number(this.gainInput.value)),
    );
    this.listen(this.rail, "dblclick", (event) => {
      if (event.target === this.autoBtn) return;
      this.setGain(1);
    });
    this.listen(
      this.rail,
      "wheel",
      (event) => {
        event.preventDefault();
        this.setGain(prefs.gain * Math.exp(-event.deltaY * 0.002));
      },
      { passive: false },
    );
    this.listen(this.autoBtn, "click", () => {
      prefs.autoScale = !prefs.autoScale;
      this.autoBtn.setAttribute("aria-pressed", String(prefs.autoScale));
      savePrefs();
      this.requestDraw();
    });

    // Overview strip: drag the box to move, its edges to zoom, click to jump.
    const overview = this.overview;
    const overviewX = (event) =>
      event.clientX - overview.getBoundingClientRect().left;
    const overviewMode = (x) => {
      const box = this.overviewBox();
      if (Math.abs(x - box.left) <= OVERVIEW_EDGE_PX) return "left";
      if (Math.abs(x - box.right) <= OVERVIEW_EDGE_PX) return "right";
      if (x > box.left && x < box.right) return "move";
      return "jump";
    };
    this.listen(overview, "mousedown", (event) => event.preventDefault());
    this.listen(overview, "pointerdown", (event) => {
      if (!this.read || event.button > 0) return;
      this.closeMenu();
      const x = overviewX(event);
      const box = this.overviewBox();
      let mode = overviewMode(x);
      if (mode === "jump") {
        const half = (box.right - box.left) / 2;
        this.scrollX = ((x - half) / box.perColumn) * prefs.cellWidth;
        mode = "move";
        this.requestDraw();
      }
      const now = mode === "move" ? this.overviewBox() : box;
      this.overviewDrag = {
        mode,
        grabOffset: x - now.left,
        fixedColumn:
          mode === "left"
            ? box.right / box.perColumn
            : box.left / box.perColumn,
      };
      overview.setPointerCapture(event.pointerId);
    });
    this.listen(overview, "pointermove", (event) => {
      if (!this.read) return;
      const x = overviewX(event);
      const drag = this.overviewDrag;
      if (!drag) {
        const mode = overviewMode(x);
        overview.style.cursor =
          mode === "move" ? "grab" : mode === "jump" ? "pointer" : "ew-resize";
        return;
      }
      const perColumn = (overview.clientWidth || 1) / this.read.n;
      if (drag.mode === "move") {
        overview.style.cursor = "grabbing";
        this.scrollX = ((x - drag.grabOffset) / perColumn) * prefs.cellWidth;
      } else {
        const pointerColumn = clamp(x / perColumn, 0, this.read.n);
        const columns = Math.max(
          OVERVIEW_MIN_COLUMNS,
          Math.abs(pointerColumn - drag.fixedColumn),
        );
        prefs.cellWidth = clamp(
          this.canvas.clientWidth / columns,
          MIN_CELL,
          MAX_CELL,
        );
        const visible = this.canvas.clientWidth / prefs.cellWidth;
        const leftColumn =
          drag.mode === "left" ? drag.fixedColumn - visible : drag.fixedColumn;
        this.scrollX = leftColumn * prefs.cellWidth;
      }
      this.requestDraw();
    });
    const endOverview = () => {
      if (!this.overviewDrag) return;
      this.overviewDrag = null;
      overview.style.cursor = "grab";
      savePrefs();
    };
    this.listen(overview, "pointerup", endOverview);
    this.listen(overview, "pointercancel", endOverview);

    // Toolbar and status bar.
    this.listen(this.baseColInput, "change", () => {
      prefs.baseColours = this.baseColInput.checked;
      savePrefs();
      this.requestDraw();
    });
    this.listen(this.rcInput, "change", () => {
      if (!this.setTrigger || !this.read) return;
      this.rcInput.disabled = true;
      this.setTrigger("orientation", {
        record: this.read.record,
        reverse_complement: this.rcInput.checked,
        at: Date.now(),
      });
    });
    for (const button of this.styleButtons) {
      this.listen(button, "click", () => {
        prefs.textStyle = button.dataset.style;
        savePrefs();
        this.applyPrefsToControls();
      });
    }
    this.listen(this.root.querySelector(".abi-tv-narrower"), "click", () =>
      this.setCellWidth(prefs.cellWidth / 1.25),
    );
    this.listen(this.root.querySelector(".abi-tv-wider"), "click", () =>
      this.setCellWidth(prefs.cellWidth * 1.25),
    );
    this.listen(this.root.querySelector(".abi-tv-fit"), "click", () => {
      if (!this.read) return;
      prefs.cellWidth = clamp(
        this.canvas.clientWidth / this.read.n,
        MIN_CELL,
        MAX_CELL,
      );
      this.scrollX = 0;
      savePrefs();
      this.requestDraw();
    });
    this.listen(this.findInput, "input", () => this.runFind(false));
    this.listen(this.findInput, "keydown", (event) => {
      if (event.key === "Enter") {
        event.preventDefault();
        if (this.goTarget) this.goTo(this.goTarget);
        else this.stepHit(event.shiftKey ? -1 : 1);
      } else if (event.key === "Escape") {
        this.findInput.value = "";
        this.runFind(false);
        this.canvas.focus({ preventScroll: true });
      }
    });
    this.listen(this.nextFlagBtn, "click", (event) =>
      this.stepFlag(event.shiftKey ? -1 : 1),
    );
    this.listen(this.undoBtn, "click", () => this.history("undo"));
    this.listen(this.shortcutsBtn, "click", () => this.toggleShortcuts());
    this.listen(this.exportBtn, "click", () => this.openExport());
    const copyKept = this.copyKeptBtn;
    this.listen(copyKept, "click", () => {
      if (!this.read) return;
      const { bases, empty } = this.copySource();
      this.copyWithFeedback(bases, copyKept, empty);
    });
    const copyFasta = this.copyFastaBtn;
    this.listen(copyFasta, "click", () => {
      if (!this.read) return;
      const { bases, header, empty } = this.copySource();
      this.copyWithFeedback(
        bases ? `>${header}\n${bases}\n` : "",
        copyFasta,
        empty,
      );
    });

    this.listen(window, "resize", () => {
      this.fitToWindow();
      this.requestDraw();
    });
    this.listen(document, "selectionchange", () => this.onSelectionChange());
    this.listen(document, "copy", (event) => this.onCopy(event));
    const darkQuery = window.matchMedia?.("(prefers-color-scheme: dark)");
    if (darkQuery) {
      this.listen(darkQuery, "change", () => {
        this.palette = this.resolvePalette();
        this.applyPalette();
        this.requestDraw();
      });
    }

    this.resizeObserver = new ResizeObserver(() => {
      this.fitToWindow();
      const width = this.root.clientWidth;
      if (width !== this.lastWidth) {
        this.lastWidth = width;
        this.renderSequence(false);
      }
      this.requestDraw();
    });
    this.resizeObserver.observe(this.traceEl);
    this.resizeObserver.observe(this.root);
    // Anything above the viewer changing height moves its top.
    const block = this.root.closest('[data-testid="stMainBlockContainer"]');
    if (block) this.resizeObserver.observe(block);
  }

  toggleShortcuts(show) {
    const open = show ?? this.shortcutsEl.hidden;
    this.shortcutsEl.hidden = !open;
    this.shortcutsBtn.setAttribute("aria-expanded", String(open));
    this.layoutBottom();
  }
}

export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  let viewer = viewers.get(parentElement);
  if (!viewer) {
    viewer = new Viewer(parentElement);
    viewers.set(parentElement, viewer);
  }
  viewer.update(data, setTriggerValue);
  return () => {
    viewer.saveView();
    viewer.destroy();
    viewers.delete(parentElement);
  };
}
