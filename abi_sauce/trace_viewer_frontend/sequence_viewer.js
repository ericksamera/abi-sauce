// abi-sauce Sequence Viewer, view of FASTA/GenBank records. Two modes:
// - "viewer": a linear overview map above full-width annotated sequence lines.
//   It selects a feature when data.select ({id, nonce}) changes.
// - "features": the circular map (circular records only) and the feature table,
//   shown in the Features dialog. A click sends the feature id as the "feature"
//   trigger.
// With data.editable (viewer mode), the status bar and a right-click menu offer
// Add feature (from the selected bases), Edit and Delete; each sends the
// "edit_feature" trigger: {action: "add", start, end, direction?},
// {action: "add", matches: [[start, end, direction], ...]}, {action: "edit",
// id} or {action: "delete", id | ids}, with a nonce. Python opens the editor or
// makes the change. A selection's menu also deletes the features under it; a
// search match's menu adds a feature there, or at every match.
// Bases are selected by the viewer, not the browser's text selection: press
// and drag anywhere on a line (any of its rows), Shift-click or Shift + arrow
// keys to extend, Ctrl/Cmd + A for all, Esc to clear. In the sequence and the
// maps the right-click menu is always the viewer's (Shift + right-click gives
// the browser's own).
// Bases are locked until Edit bases (data.bases.editing). Then letters, Delete,
// Backspace, cut and paste change them: each edit is drawn at once and sent as
// the "edit_bases" trigger, numbered, until the page answers with the last
// number it made (data.bases.ack).
// Mounted with st.components.v2 (isolate_styles=False). Positions are 1-based
// on the shown strand.

const PREFS_KEY = "abi-sauce.sequence-viewer.v1";
const MAX_BASES = 300000;
const SVG_NS = "http://www.w3.org/2000/svg";
const ROW = Object.freeze({ ruler: 14, bases: 20, feature: 22, pad: 8 });
const CIRCLE = Object.freeze({
  width: 560,
  height: 480,
  cx: 280,
  cy: 240,
  r: 150,
});
// The circular map popped out: room at the sides (viewBox units), and more
// features labelled, in smaller type, closer together.
const CIRCLE_LARGE = Object.freeze({
  pad: 90,
  labels: 30,
  spacing: 0.14,
  chars: 40,
  minShare: 0.004,
});
const LINEAR = Object.freeze({ width: 1344, margin: 28, top: 44, lane: 22 });
// The strip above the sequence, in the same units as LINEAR.
const STRIP = Object.freeze({
  height: 32,
  text: 11,
  bone: 16,
  feature: 19,
  featureHeight: 11,
  featureText: 27.5,
});
// How near a box edge counts as taking hold of it.
const STRIP_GRIP = 7;
// The fewest bases a drag of the box's edge can zoom to.
const MIN_ZOOM_BASES = 20;
// Zoom: how many pixels a base gets. 100% is the letters as they are; below
// that the bases are drawn as a strip, with letters while they are big enough,
// then one block each, then a plain bar.
const MIN_ZOOM_PX = 0.004;
const ZOOM_STEP = 1.6;
const STRIP_LETTER_SHARE = 0.5;
const MIN_BLOCK_PX = 0.35;
// How far apart the ruler's numbers are, at least.
const TICK_GAP_PX = 64;
const BASE_FILL = Object.freeze({
  A: "#5aa469",
  C: "#5b86b8",
  G: "#c99a4e",
  T: "#b96a6a",
});
const OTHER_FILL = "#94a3b8";

const MAX_LABEL_ROWS = 4;
// Features under a selection listed one by one in its menu.
const MENU_FEATURES = 5;
// At most this many matches become features in one go.
const MAX_MATCH_FEATURES = 200;
// Panes (the Sequence Viewer page): the view fills the window below its top,
// as the trace viewer does. The sequence is the main pane; the map, the
// circular map and the feature table are tabs of a bottom pane.
const FILL_GAP = 12;
const MIN_FILL_HEIGHT = 520;
const MIN_MAIN_HEIGHT = 160;
const MIN_BOTTOM_HEIGHT = 96;
const DEFAULT_BOTTOM_SHARE = 0.34;
// Each tab keeps its own pane height. The map tab starts fitted to the map;
// a drag that ends this close (px) to that height goes back to fitting it.
const BOTTOM_TABS = ["circular", "features"];
// A circular record's sequence loops when scrolled past either end: it is
// drawn three times and the scroll kept in the middle copy. Up to this length
// (the copies are real lines).
const LOOP_MAX_BASES = 120000;
// A press that moves this far (px) selects bases; less is a click.
const DRAG_START_PX = 4;
// While selecting, the pane scrolls once the pointer is this close (px) to
// its top or bottom edge, or past it: inside its padding, so selecting on
// the first or last line in view doesn't scroll it.
const AUTOSCROLL_EDGE = 8;
// A Mac's Control-click is a right-click.
const IS_MAC = /Mac|iPhone|iPad/.test(
  navigator.platform || navigator.userAgent || "",
);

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

// Codons in a translation table's 64 letters: TTT, TTC, TTA, TTG, TCT…
const CODON_ORDER = "TCAG";
const BASE_LETTERS = new Set("ACGTURYKMSWBDHVN");
// Edits typed this close together (ms) go to the page together.
const SEND_AFTER = 40;
// No answer for this long (ms): send them again.
const RESEND_AFTER = 5000;
const SAY_MS = 6000;

const clamp = (value, lo, hi) => Math.max(lo, Math.min(hi, value));
const fmt = (number) => number.toLocaleString("en-US");
const complement = (text) =>
  [...text].map((letter) => COMPLEMENT[letter] || "N").join("");
const reverseComplement = (text) => [...complement(text)].reverse().join("");

const prefs = loadPrefs();
const viewers = new WeakMap();

function loadPrefs() {
  const defaults = {
    features: true,
    translation: true,
    bothStrands: false,
    bottomByTab: { map: null, circular: null, features: null },
    bottomOpen: true,
    bottomTab: "map",
    zoom: null,
  };
  try {
    const stored = JSON.parse(window.localStorage.getItem(PREFS_KEY) || "{}");
    const height = (value) => {
      const number = Number(value);
      return Number.isFinite(number) && number > 0 ? number : null;
    };
    // One height for every tab before: it carries over, except to the map.
    const old = height(stored.bottom);
    const byTab = stored.bottomByTab || {};
    return {
      features: stored.features !== false,
      translation: stored.translation !== false,
      bothStrands: stored.bothStrands === true,
      bottomByTab: {
        map: height(byTab.map),
        circular: height(byTab.circular) ?? old,
        features: height(byTab.features) ?? old,
      },
      bottomOpen: stored.bottomOpen !== false,
      bottomTab: BOTTOM_TABS.includes(stored.bottomTab)
        ? stored.bottomTab
        : defaults.bottomTab,
      // Pixels a base gets, "fit" for the whole sequence, or null for 100%.
      zoom:
        stored.zoom === "fit"
          ? "fit"
          : Number(stored.zoom) > 0
            ? Number(stored.zoom)
            : null,
    };
  } catch (_error) {
    return defaults;
  }
}

function savePrefs() {
  try {
    window.localStorage.setItem(PREFS_KEY, JSON.stringify(prefs));
  } catch (_error) {
    // Preferences then last for this tab only.
  }
}

// The class Streamlit gives an element with a key: st-key- and the key, with
// anything but letters, digits, _ and - as -.
const cssKey = (key) => String(key).replace(/[^A-Za-z0-9_-]/g, "-");

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

function svg(tag, attributes = {}, text) {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [name, value] of Object.entries(attributes))
    node.setAttribute(name, String(value));
  if (text !== undefined) node.textContent = text;
  return node;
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

// Matches of a base query on either strand, as [first, last, strand]: strand 1
// where the query reads on the shown strand, -1 where its reverse complement
// does, 0 where both do (a palindrome).
function findMatches(sequence, rawQuery) {
  const query = rawQuery.toUpperCase().replace(/\s/g, "");
  if (query.length < 2 || [...query].some((letter) => !IUPAC[letter]))
    return [];
  const pattern = (text) =>
    [...text]
      .map((letter) =>
        IUPAC[letter].length === 1 ? IUPAC[letter] : `[${IUPAC[letter]}]`,
      )
      .join("");
  const reverse = reverseComplement(query);
  const found = new Map();
  const texts =
    reverse === query
      ? [[query, 0]]
      : [
          [query, 1],
          [reverse, -1],
        ];
  for (const [text, strand] of texts) {
    const matcher = new RegExp(`(?=(${pattern(text)}))`, "g");
    let match = matcher.exec(sequence);
    while (match) {
      const earlier = found.get(match.index);
      found.set(match.index, [
        match.index + 1,
        match.index + query.length,
        earlier && earlier[2] !== strand ? 0 : strand,
      ]);
      matcher.lastIndex = match.index + 1;
      match = matcher.exec(sequence);
    }
  }
  return [...found.values()].sort((a, b) => a[0] - b[0]);
}

// ---- editing bases: the same rules as abi_sauce/base_editing.py -----------

// Where a range (edges [first, last]) is after the bases between two edges
// became `added` others; null once none of it is left. Shown the other way
// round (turned), an edge inside them keeps its place from their far end.
function movedRange([first, last], start, end, added, turned) {
  const shift = added - (end - start);
  const inside = (edge) =>
    turned
      ? start + added - Math.min(end - edge, added)
      : start + Math.min(edge - start, added);
  const a =
    first < start || (first === start && end > start)
      ? first
      : first >= end
        ? first + shift
        : inside(first);
  const b = last <= start ? last : last >= end ? last + shift : inside(last);
  return b > a ? [a, b] : null;
}

function movedParts(parts, start, end, added, data) {
  const { length } = data;
  const circular = data.topology === "circular";
  const turned = data.orientation === "reverse_complement";
  const edges = parts.map(([a, b]) => [a - 1, b]);
  let moved = null;
  if (start === end && added) {
    // Typed where two parts of a feature meet: inside the feature.
    const atOrigin = circular && (start === 0 || start === length);
    const left = edges.findIndex(([, b]) => b === (atOrigin ? length : start));
    const right = edges.findIndex(([a]) => a === (atOrigin ? 0 : start));
    if (left >= 0 && right >= 0 && left !== right) {
      const grown = (atOrigin ? start === 0 : turned) ? right : left;
      moved = edges.map(([a, b], k) =>
        k === grown
          ? [a, b + added]
          : a >= start
            ? [a + added, b + added]
            : [a, b],
      );
    }
  }
  moved ??= edges
    .map((range) => movedRange(range, start, end, added, turned))
    .filter(Boolean);
  return moved.map(([a, b]) => [a + 1, b]);
}

// The payload as it will be once the page has made an edit.
function withEdit(data, { start, end, text }) {
  const added = text.length;
  const shift = added - (end - start);
  const sequence =
    data.sequence.slice(0, start) + text + data.sequence.slice(end);
  const next = { ...data, sequence, length: sequence.length };
  next.features = data.features
    .map((feature) => {
      const parts = movedParts(feature.parts, start, end, added, data);
      if (!parts.length) return null;
      const moved = {
        ...feature,
        was: feature.was ?? feature.id,
        parts,
        start: Math.min(...parts.map(([a]) => a)),
        end: Math.max(...parts.map(([, b]) => b)),
        length: parts.reduce((sum, [a, b]) => sum + b - a + 1, 0),
      };
      if (
        (feature.translation || feature.type === "CDS") &&
        feature.start - 1 <= end &&
        feature.end >= start
      )
        moved.translation = translated(moved, next);
      return moved;
    })
    .filter(Boolean)
    // The page numbers what is left the same way.
    .map((feature, id) => ({ ...feature, id }));
  const typed = [];
  let fromFile = end - start;
  for (const [first, last] of data.typed || []) {
    const a = first - 1;
    fromFile -= Math.max(0, Math.min(last, end) - Math.max(a, start));
    if (a < start) typed.push([a, Math.min(last, start)]);
    if (last > end) typed.push([Math.max(a, end) + shift, last + shift]);
  }
  if (added) typed.push([start, start + added]);
  typed.sort((x, y) => x[0] - y[0]);
  next.typed = typed
    .reduce((merged, [a, b]) => {
      const before = merged[merged.length - 1];
      if (before && a <= before[1]) before[1] = Math.max(before[1], b);
      else merged.push([a, b]);
      return merged;
    }, [])
    .map(([a, b]) => [a + 1, b]);
  const cuts = data.cuts || [];
  next.cuts = cuts
    .filter((cut) => cut <= start || cut >= end)
    .map((cut) => (cut <= start ? cut : cut + shift));
  if (!added && (fromFile || cuts.some((cut) => cut > start && cut < end)))
    next.cuts.push(start);
  next.cuts = [...new Set(next.cuts)];
  return next;
}

// A coding feature's translation, until the page's own comes.
function translated(feature, { sequence, codes }) {
  const letters = codes?.[feature.table];
  if (!letters) return null;
  const dna = feature.parts
    .map(([a, b]) => {
      const piece = sequence.slice(a - 1, b);
      return feature.strand === -1 ? reverseComplement(piece) : piece;
    })
    .join("")
    .slice(feature.codon_start - 1);
  let protein = "";
  for (let k = 0; k + 3 <= dna.length; k += 3) {
    const [a, b, c] = [0, 1, 2].map((n) => CODON_ORDER.indexOf(dna[k + n]));
    protein += a < 0 || b < 0 || c < 0 ? "X" : letters[16 * a + 4 * b + c];
  }
  if (!protein) return null;
  const stop = protein.indexOf("*");
  return {
    codon_start: feature.codon_start,
    tone: "ok",
    protein,
    amino_acids: stop < 0 ? protein.length : stop,
    note: null,
  };
}

// Pasted text as bases: FASTA headers, numbers and spaces taken out. Returns
// {bases} or {problem}.
function readPaste(text) {
  const lines = text.split(/\r?\n/);
  if (lines.filter((line) => /^\s*>/.test(line)).length > 1)
    return { problem: "That is more than one FASTA record" };
  const bases = lines
    .filter((line) => !/^\s*>/.test(line))
    .join("")
    .replace(/\bORIGIN\b/i, "")
    .replace(/[\s\d/]+/g, "")
    .toUpperCase()
    .replaceAll("U", "T");
  const other = [...new Set(bases)].filter((base) => !BASE_LETTERS.has(base));
  if (other.length)
    return { problem: `Not DNA letters: ${other.slice(0, 8).join(" ")}` };
  return bases ? { bases } : { problem: "Nothing to paste" };
}

// Where the caret goes when the bases change from under it (an undo): after
// what changed. In a run of one base that is several places: the one that goes
// with where the caret was, if it is one of them.
function changedEdge(before, after, caret) {
  const edge = caret === null ? -1 : caret + after.length - before.length;
  if (edge >= 0) {
    const kept = Math.min(edge, caret);
    if (
      before.slice(0, kept) === after.slice(0, kept) &&
      before.slice(caret) === after.slice(edge)
    )
      return edge;
  }
  const most = Math.min(before.length, after.length);
  let head = 0;
  while (head < most && before[head] === after[head]) head += 1;
  let tail = 0;
  while (
    tail < most - head &&
    before[before.length - 1 - tail] === after[after.length - 1 - tail]
  )
    tail += 1;
  return after.length - tail;
}

// The ruler's step at this zoom: 10, 20, 50, 100 and so on.
function tickStepFor(basePx) {
  for (let power = 1; power <= 9; power += 1)
    for (const lead of [1, 2, 5]) {
      const step = lead * 10 ** power;
      if (step * basePx >= TICK_GAP_PX) return step;
    }
  return 10 ** 9;
}

function niceStep(length, targetTicks) {
  const rough = length / targetTicks;
  const magnitude = 10 ** Math.floor(Math.log10(Math.max(rough, 1)));
  for (const factor of [1, 2, 5, 10]) {
    if (factor * magnitude >= rough) return factor * magnitude;
  }
  return 10 * magnitude;
}

// The editor's direction for a strand on the shown sequence.
const DIRECTION_OF = { 1: "forward", "-1": "reverse", 0: "none" };

function matchStrandText(strand) {
  return strand === 1
    ? "on the strand shown"
    : strand === -1
      ? "on the other strand"
      : "on both strands";
}

// A feature's direction on the shown strand: 1, -1, or 0 for none.
function directionArrow(strand) {
  return strand === 1 ? "→" : strand === -1 ? "←" : "—";
}

function directionText(strand) {
  return strand === 1
    ? "forward strand"
    : strand === -1
      ? "reverse strand"
      : "no direction";
}

function locationText(feature) {
  const parts = [...feature.parts].sort((a, b) => a[0] - b[0]);
  if (parts.length <= 3)
    return parts.map(([a, b]) => `${fmt(a)}–${fmt(b)}`).join(", ");
  return `${fmt(feature.start)}–${fmt(feature.end)} (${parts.length} parts)`;
}

const TEMPLATE = `
  <div class="abi-sv-layout">
    <div class="abi-sv-map"></div>
    <div class="abi-sv-table-wrap">
      <table class="abi-sv-table">
        <thead><tr><th scope="col">Feature</th><th scope="col">Type</th><th scope="col">Location</th><th scope="col" class="abi-sv-center">Direction</th><th scope="col" class="abi-sv-right">Length</th><th scope="col" class="abi-sv-right">Protein</th></tr></thead>
        <tbody></tbody>
      </table>
    </div>
    <div class="abi-sv-seqpanel">
      <div class="abi-tv-toolbar abi-sv-toolbar">
        <span class="abi-sv-drop" data-drop="view">
          <button type="button" class="abi-tv-btn abi-sv-drop-btn" aria-haspopup="true" aria-expanded="false" title="What the sequence shows">View ▾</button>
          <div class="abi-tv-menu abi-sv-pop abi-sv-view-pop" hidden>
            <label class="abi-tv-ctl abi-sv-if-features"><input type="checkbox" class="abi-sv-show-features">Features</label>
            <label class="abi-tv-ctl abi-sv-if-features"><input type="checkbox" class="abi-sv-show-translation">Translation of the picked CDS</label>
            <label class="abi-tv-ctl"><input type="checkbox" class="abi-sv-show-both">Both strands</label>
            <div class="abi-sv-orient" hidden>
              <div class="abi-tv-menu-rule"></div>
              <label class="abi-tv-ctl abi-tv-orient"><input type="checkbox" role="switch" class="abi-tv-switch abi-sv-rc">Reverse-complement</label>
              <div class="abi-sv-pop-note">Saved with the sequence, so exports, BLAST and alignments use it too.</div>
            </div>
          </div>
        </span>
        <span class="abi-sv-drop" data-drop="tools" hidden>
          <button type="button" class="abi-tv-btn abi-sv-drop-btn" aria-haspopup="menu" aria-expanded="false" title="Add, find and download features">Features ▾</button>
          <div class="abi-tv-menu abi-sv-pop" role="menu" hidden></div>
        </span>
        <button type="button" class="abi-tv-btn abi-sv-undo" hidden>↶ Undo</button>
        <button type="button" class="abi-tv-btn abi-sv-redo" hidden>↷ Redo</button>
        <button type="button" class="abi-tv-btn abi-sv-bases-btn" aria-pressed="false" hidden>Edit bases</button>
        <span class="abi-sv-zoom" hidden>
          <button type="button" class="abi-tv-btn abi-sv-zoom-out" title="Zoom out (Ctrl+− or Ctrl+scroll)" aria-label="Zoom out">−</button>
          <span class="abi-sv-drop" data-drop="zoom">
            <button type="button" class="abi-tv-btn abi-sv-drop-btn abi-sv-zoom-label" aria-haspopup="menu" aria-expanded="false" title="How much of the sequence is shown at once">100% ▾</button>
            <div class="abi-tv-menu abi-sv-pop" role="menu" hidden></div>
          </span>
          <button type="button" class="abi-tv-btn abi-sv-zoom-in" title="Zoom in (Ctrl++ or Ctrl+scroll)" aria-label="Zoom in">+</button>
        </span>
        <span class="abi-sv-drop" data-drop="copy">
          <button type="button" class="abi-tv-btn abi-sv-drop-btn abi-sv-copy" aria-haspopup="menu" aria-expanded="false">Copy ▾</button>
          <div class="abi-tv-menu abi-sv-pop" role="menu" hidden></div>
        </span>
        <span class="abi-sv-findbox">
          <input type="search" class="abi-tv-find abi-sv-find" placeholder="Find bases or a feature, or go to 1234" aria-label="Find bases or a feature, or go to a position" title="Bases (IUPAC letters) are found on both strands, and a name finds features. A number goes to that position; a range such as 1200-1300 selects it. Enter goes to the next match." spellcheck="false" autocomplete="off">
          <span class="abi-tv-find-count" role="status"></span>
        </span>
      </div>
      <div class="abi-sv-strip" hidden></div>
      <div class="abi-sv-seq" tabindex="0" aria-label="Sequence with features"></div>
      <div class="abi-tv-status abi-sv-status">
        <span class="abi-sv-detail"></span>
        <span class="abi-sv-note"></span>
        <button type="button" class="abi-tv-btn abi-sv-mark" title="Add a variation feature over this change, with what was there in its note" hidden>Mark as a feature</button>
        <button type="button" class="abi-tv-btn abi-sv-save" hidden>Download GenBank</button>
        <span class="abi-tv-sel"></span>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-sv-add" hidden>Add feature</button>
        <button type="button" class="abi-tv-btn abi-sv-copy-dna" hidden>Copy DNA</button>
        <button type="button" class="abi-tv-btn abi-sv-copy-protein" hidden>Copy protein</button>
        <button type="button" class="abi-tv-btn abi-sv-edit" title="Edit this feature (Enter, or double-click it)" hidden>Edit</button>
        <button type="button" class="abi-tv-btn abi-sv-delete" title="Delete this feature (Delete); its bases stay" hidden>Delete</button>
      </div>
    </div>
    <div class="abi-tv-divider abi-sv-divider" role="separator" aria-orientation="horizontal" tabindex="0" aria-label="Resize the bottom pane" title="Drag to resize the bottom pane. Double-click to hide or show it." hidden><i></i></div>
    <div class="abi-tv-bottom abi-sv-bottom" hidden>
      <div class="abi-tv-tabs" role="tablist" aria-label="About this sequence">
        <button type="button" role="tab" class="abi-tv-tab" data-tab="circular">Circular map</button>
        <button type="button" role="tab" class="abi-tv-tab" data-tab="features">Features</button>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-sv-popout" title="Open the circular map larger, over the page (Esc closes it)" hidden>⤢ Open larger</button>
        <button type="button" class="abi-tv-btn abi-tv-collapse" aria-expanded="true"></button>
      </div>
      <div class="abi-tv-panel" data-panel="circular" role="tabpanel"><div class="abi-sv-map abi-sv-circmap"></div></div>
      <div class="abi-tv-panel" data-panel="features" role="tabpanel"></div>
    </div>
  </div>
  <div class="abi-tv abi-sv-modal" role="dialog" aria-modal="true" aria-label="Circular map" hidden>
    <div class="abi-sv-modal-box">
      <div class="abi-sv-modal-head">
        <span class="abi-sv-modal-title"></span>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-sv-modal-close" aria-label="Close" title="Close (Esc)">✕</button>
      </div>
      <div class="abi-sv-map abi-sv-modal-map"></div>
      <div class="abi-sv-modal-foot">Click a feature to show it in the sequence, or the ring to go to that position. Point at a feature for its name.</div>
    </div>
  </div>
  <div class="abi-tv-menu abi-sv-menu" role="menu" hidden></div>
  <span class="abi-tv-probe"></span>
`;

class SequenceViewer {
  constructor(parent) {
    this.root = el("div", "abi-tv abi-sv");
    this.root.innerHTML = TEMPLATE;
    parent.appendChild(this.root);
    const $ = (selector) => this.root.querySelector(selector);
    this.layout = $(".abi-sv-layout");
    this.mapEl = $(".abi-sv-map");
    this.tableWrap = $(".abi-sv-table-wrap");
    this.tableBody = $(".abi-sv-table tbody");
    this.seqEl = $(".abi-sv-seq");
    this.findInput = $(".abi-sv-find");
    this.findCount = $(".abi-tv-find-count");
    this.detailEl = $(".abi-sv-detail");
    this.noteEl = $(".abi-sv-note");
    this.selEl = $(".abi-tv-sel");
    this.copyBtn = $(".abi-sv-copy");
    this.undoBtn = $(".abi-sv-undo");
    this.redoBtn = $(".abi-sv-redo");
    this.saveBtn = $(".abi-sv-save");
    this.basesBtn = $(".abi-sv-bases-btn");
    this.markBtn = $(".abi-sv-mark");
    this.zoomGroup = $(".abi-sv-zoom");
    this.zoomInBtn = $(".abi-sv-zoom-in");
    this.zoomOutBtn = $(".abi-sv-zoom-out");
    this.zoomLabel = $(".abi-sv-zoom-label");
    this.drops = Object.fromEntries(
      [...this.root.querySelectorAll(".abi-sv-drop")].map((drop) => [
        drop.dataset.drop,
        {
          el: drop,
          button: drop.querySelector(".abi-sv-drop-btn"),
          pop: drop.querySelector(".abi-sv-pop"),
        },
      ]),
    );
    this.drops.tools.fill = (pop) => this.fillToolsMenu(pop);
    this.drops.copy.fill = (pop) => this.fillCopyMenu(pop);
    this.drops.zoom.fill = (pop) => this.fillZoomMenu(pop);
    this.headerEl = null;
    this.copyDnaBtn = $(".abi-sv-copy-dna");
    this.copyProteinBtn = $(".abi-sv-copy-protein");
    this.addBtn = $(".abi-sv-add");
    this.editBtn = $(".abi-sv-edit");
    this.deleteBtn = $(".abi-sv-delete");
    this.menu = $(".abi-sv-menu");
    this.showFeatures = $(".abi-sv-show-features");
    this.showTranslation = $(".abi-sv-show-translation");
    this.showBoth = $(".abi-sv-show-both");
    this.probe = $(".abi-tv-probe");
    this.seqPanel = $(".abi-sv-seqpanel");
    this.toolbarEl = $(".abi-sv-seqpanel .abi-tv-toolbar");
    this.statusEl = $(".abi-sv-status");
    this.orientEl = $(".abi-sv-orient");
    this.rcInput = $(".abi-sv-rc");
    this.dividerEl = $(".abi-sv-divider");
    this.stripEl = $(".abi-sv-strip");
    this.bottomEl = $(".abi-sv-bottom");
    this.collapseBtn = $(".abi-sv-bottom .abi-tv-collapse");
    this.tabStrip = $(".abi-sv-bottom .abi-tv-tabs");
    this.tabButtons = [...this.tabStrip.querySelectorAll(".abi-tv-tab")];
    this.panels = Object.fromEntries(
      [...this.bottomEl.querySelectorAll(".abi-tv-panel")].map((panel) => [
        panel.dataset.panel,
        panel,
      ]),
    );
    this.circEl = $(".abi-sv-circmap");
    // The circular map, popped out over the page.
    this.popoutBtn = $(".abi-sv-popout");
    this.modalEl = $(".abi-sv-modal");
    this.modalMap = $(".abi-sv-modal-map");
    this.modalTitle = $(".abi-sv-modal-title");
    this.modalClose = $(".abi-sv-modal-close");
    this.modalOpen = false;

    // Panes: set from the payload (see setPanes).
    this.panes = false;
    this.fillHeight = 0;
    this.dividerDrag = null;
    // The circular loop: whether it is on, its copies' height and where the
    // middle copy starts.
    this.looping = false;
    this.lapHeight = 0;
    this.lapTop = 0;
    this.lap = null;
    this.smoothUntil = 0;
    this.viewMarkers = [];

    this.data = null;
    this.signature = null;
    this.mode = "viewer";
    this.editable = false;
    this.menuOpen = false;
    this.setTrigger = null;
    this.selectNonce = null;
    // The picked feature, and the coding sequence whose translation is shown:
    // the last one picked, so that a click on a base doesn't move the lines.
    this.selected = null;
    this.translated = null;
    this.hits = [];
    this.hitIndex = -1;
    this.featureHits = [];
    // Selected bases [first, last] (1-based, shown strand), and the edges
    // they run between: an edge is the number of bases before it. The
    // selection started at edgeAnchor (Shift extends from there) and
    // edgeFocus is its moving end; with both the same it is a caret between
    // two bases. A picked feature keeps its own ends there, for Shift.
    this.selRange = null;
    this.edgeAnchor = null;
    this.edgeFocus = null;
    // An edge between two lines is the end of one and the start of the next:
    // whether the caret shows at the end.
    this.caretAtLineEnd = false;
    // Editing bases: edits the page hasn't answered yet, numbered for this
    // viewer; what waits for them to be; and the run of typing they belong to
    // (one step to undo), which goes on while the caret is where it left it.
    this.client = Math.random().toString(36).slice(2);
    this.pending = [];
    this.lastSeq = 0;
    this.sentSeq = 0;
    this.ackSeq = 0;
    this.waiting = [];
    this.holding = null;
    this.run = { group: 0, kind: null, edge: null };
    this.editFrame = 0;
    this.said = null;
    this.selDrag = null;
    this.paintedSel = null;
    this.suppressClick = false;
    this.goTarget = null;
    this.scrollFrame = 0;
    this.charW = 0;
    this.perLine = 0;
    this.lineTops = [];
    this.listeners = [];

    this.showFeatures.checked = prefs.features;
    this.showTranslation.checked = prefs.translation;
    this.showBoth.checked = prefs.bothStrands;
    this.bindEvents();
  }

  listen(target, type, handler, options) {
    target.addEventListener(type, handler, options);
    this.listeners.push(() =>
      target.removeEventListener(type, handler, options),
    );
  }

  destroy() {
    this.modalEl.remove();
    this.resizeObserver?.disconnect();
    clearTimeout(this.settleTimer);
    clearTimeout(this.sendTimer);
    clearTimeout(this.holdTimer);
    clearTimeout(this.sayTimer);
    cancelAnimationFrame(this.scrollFrame);
    cancelAnimationFrame(this.editFrame);
    for (const remove of this.listeners) remove();
    this.listeners = [];
    this.root.remove();
  }

  // ---- data -------------------------------------------------------------

  update(payload, setTriggerValue) {
    if (!payload || !payload.sequence) return;
    this.setTrigger = setTriggerValue || null;
    const wasEditing = this.editingBases();
    const data = this.takeAnswer(payload);
    const mode = data.mode === "features" ? "features" : "viewer";
    const editable = mode === "viewer" && Boolean(data.editable);
    this.setPanes(mode === "viewer" && data.panes === true);
    // The Reverse-complement switch: saved with the sequence by the page.
    this.orientEl.hidden = !(mode === "viewer" && data.can_orient);
    this.rcInput.checked = data.orientation === "reverse_complement";
    this.rcInput.disabled = false;
    const signature = `${mode}\u0000${data.record}\u0000${data.orientation}\u0000${data.length}\u0000${data.features.length}\u0000${data.features_key ?? ""}\u0000${data.sequence_key ?? ""}\u0000${this.pending.at(-1)?.seq ?? ""}`;
    if (signature !== this.signature) {
      this.signature = signature;
      this.mode = mode;
      this.editable = editable;
      this.closeMenu();
      this.load(data);
    } else {
      if (editable !== this.editable) this.editable = editable;
      this.data = {
        ...this.data,
        unsaved: data.unsaved,
        tools: data.tools,
        bases: data.bases,
      };
      this.updateStatus();
      // A rerun can change what sits above the view (a notice, say).
      this.fitToWindow();
    }
    this.applySelection(data);
    if (this.editingBases() && !wasEditing) this.beginEditing();
    this.root.classList.toggle("abi-sv-editing", this.editingBases());
    this.afterAnswer(data);
    // On a first mount the page may not have laid out yet.
    if (this.panes) requestAnimationFrame(() => this.fitToWindow());
  }

  // ---- panes ----------------------------------------------------------------

  // Move the map above the sequence, as a strip, and the table into the
  // bottom pane (panes are only ever turned on: the dialog never has them).
  setPanes(on) {
    if (!on || this.panes) return;
    this.panes = true;
    this.root.classList.add("abi-sv-panes");
    this.dividerEl.hidden = false;
    this.bottomEl.hidden = false;
    this.stripEl.appendChild(this.mapEl);
    this.stripEl.hidden = false;
    this.panels.features.appendChild(this.tableWrap);
    const block = this.root.closest('[data-testid="stMainBlockContainer"]');
    if (block) this.resizeObserver?.observe(block);
  }

  // Fill the window from the view's top down, less FILL_GAP. Below
  // MIN_FILL_HEIGHT the panes keep their minimums and the page scrolls.
  fitToWindow() {
    if (!this.panes || !this.data || !this.root.isConnected) return;
    this.placeToolbar();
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
    this.layoutPanes();
  }

  // The bottom pane's height; the sequence takes the rest.
  layoutPanes() {
    if (!this.panes) return;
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
    } else {
      const outer = (node) => {
        if (node.hidden || node.classList.contains("abi-sv-lifted")) return 0;
        const style = getComputedStyle(node);
        return (
          node.offsetHeight +
          parseFloat(style.marginTop || "0") +
          parseFloat(style.marginBottom || "0")
        );
      };
      const total = this.fillHeight || this.root.clientHeight;
      const others = [
        this.toolbarEl,
        this.stripEl,
        this.statusEl,
        this.dividerEl,
      ].reduce((sum, node) => sum + outer(node), 0);
      const room = total - others;
      const tab = this.currentTab();
      const wanted =
        prefs.bottomByTab[tab] ?? Math.round(room * DEFAULT_BOTTOM_SHARE);
      const height = clamp(
        wanted,
        MIN_BOTTOM_HEIGHT,
        Math.max(MIN_BOTTOM_HEIGHT, room - MIN_MAIN_HEIGHT),
      );
      this.bottomWanted = height;
      this.bottomEl.style.height = `${Math.floor(height)}px`;
      // The circular map fits the pane, under its tabs.
      this.circEl.style.setProperty(
        "--abi-sv-circ-height",
        `${Math.max(160, Math.floor(height) - 60)}px`,
      );
    }
    this.setupLoop();
  }

  currentTab() {
    const tabs = this.availableTabs();
    return tabs.includes(prefs.bottomTab) ? prefs.bottomTab : tabs[0];
  }

  // Remember a pane height (px) for the tab shown.
  setBottomHeight(height) {
    const tab = this.currentTab();
    if (!tab) return;
    prefs.bottomByTab[tab] = height;
    this.layoutPanes();
    prefs.bottomByTab[tab] = this.bottomWanted;
  }

  availableTabs() {
    const tabs = [];
    if (this.data?.topology === "circular") tabs.push("circular");
    if (this.features?.length) tabs.push("features");
    return tabs;
  }

  applyTab() {
    if (!this.panes || !this.data) return;
    const tabs = this.availableTabs();
    const tab = tabs.includes(prefs.bottomTab) ? prefs.bottomTab : tabs[0];

    // A linear record with no features has nothing to put in the pane.
    this.bottomEl.hidden = !tabs.length;
    this.dividerEl.hidden = !tabs.length;
    const labels = {
      circular: "Circular map",
      features: `Features · ${fmt(this.features.length)}`,
    };
    for (const button of this.tabButtons) {
      const name = button.dataset.tab;
      button.hidden = !tabs.includes(name);
      button.textContent = labels[name];
      button.setAttribute("aria-selected", String(name === tab));
    }
    for (const [name, panel] of Object.entries(this.panels))
      panel.hidden = name !== tab;
    this.popoutBtn.hidden = tab !== "circular";
  }

  // ---- the toolbar -------------------------------------------------------------

  // The menus come first and Find last, at the right: a Streamlit toast
  // (top right) then covers the find box for a moment, not the buttons.
  // With data.toolbar_into (a container key), the toolbar moves up into that
  // row of the page (the header, beside the sample picker) when it fits on
  // one line to the right of what the row holds; otherwise it keeps its own
  // row above the sequence.
  placeToolbar() {
    const bar = this.toolbarEl;
    bar.classList.remove("abi-sv-lifted");
    bar.style.left = bar.style.top = bar.style.width = "";
    const key = this.data?.toolbar_into;
    const header = key
      ? document.querySelector(`.st-key-${cssKey(key)}`)
      : null;
    if (!header) return;
    if (header !== this.headerEl) {
      this.headerEl = header;
      this.resizeObserver?.observe(header);
    }
    const box = header.getBoundingClientRect();
    // What the row shows: not the wrapper of the hidden feature tools, which
    // can stretch across the rest of the row.
    const tools = Object.values(this.data.tools || {})
      .filter((value) => typeof value === "string" && !value.includes(" "))
      .map((value) => `.st-key-${cssKey(value)}`)
      .join(",");
    let used = box.left;
    for (const child of header.children) {
      if (tools && child.querySelector(tools)) continue;
      const part = child.getBoundingClientRect();
      if (part.width > 2 && part.height > 2) used = Math.max(used, part.right);
    }
    const gap = 24;
    const width = Math.floor(box.right - used - gap);
    if (width < 320) return;
    bar.classList.add("abi-sv-lifted");
    const base = (bar.offsetParent || this.root).getBoundingClientRect();
    bar.style.width = `${width}px`;
    bar.style.left = `${Math.round(used + gap - base.left)}px`;
    bar.style.top = `${Math.round(box.top + (box.height - bar.offsetHeight) / 2 - base.top)}px`;
    // Not if it would need a second line there.
    if (bar.scrollWidth > bar.clientWidth + 1) {
      bar.classList.remove("abi-sv-lifted");
      bar.style.left = bar.style.top = bar.style.width = "";
    }
  }

  // Room in the find box for its count ("3 of 12 · both strands").
  fitFindCount() {
    const width = this.findCount.textContent ? this.findCount.offsetWidth : 0;
    this.findInput.style.paddingRight = width ? `${width + 36}px` : "";
  }

  // View ▾, Features ▾ and Copy ▾: one open at a time.
  toggleDrop(name) {
    const drop = this.drops[name];
    const opening = drop.pop.hidden;
    this.closeDrops();
    if (!opening) return;
    this.closeMenu();
    drop.fill?.(drop.pop);
    drop.pop.hidden = false;
    drop.button.setAttribute("aria-expanded", "true");
    drop.pop
      .querySelector("button:not(:disabled), input:not(:disabled)")
      ?.focus({ preventScroll: true });
  }

  closeDrops() {
    for (const drop of Object.values(this.drops)) {
      if (drop.pop.hidden) continue;
      drop.pop.hidden = true;
      drop.button.setAttribute("aria-expanded", "false");
    }
  }

  dropItem(label, note, action, disabled = false) {
    const item = el("button", "abi-tv-menu-item");
    item.type = "button";
    item.disabled = disabled;
    item.setAttribute("role", "menuitem");
    item.append(el("span", "", label), el("span", "abi-tv-menu-note", note));
    item.addEventListener("click", () => {
      this.closeDrops();
      action();
    });
    return item;
  }

  // Click one of the page's own buttons (the feature tools, hidden in the
  // header row) by its widget key.
  clickPageButton(key) {
    this.whenSaved(() => {
      const button = key
        ? document.querySelector(`.st-key-${cssKey(key)} button`)
        : null;
      if (button && !button.disabled) button.click();
    });
  }

  // Undo or redo: keys typed before its answer wait for it.
  stepHistory(redo) {
    this.whenSaved(() => {
      const tools = this.data?.tools || {};
      const key = redo ? tools.redo : tools.undo;
      if (!key) return;
      if (this.editingBases()) {
        this.holding = this.answerKey(this.data);
        clearTimeout(this.holdTimer);
        this.holdTimer = setTimeout(() => this.release(), 3000);
      }
      const button = document.querySelector(`.st-key-${cssKey(key)} button`);
      button?.click();
    });
  }

  fillToolsMenu(pop) {
    const tools = this.data?.tools || {};
    const sel = this.selRange;
    const items = [
      this.dropItem(
        "Add feature…",
        sel ? `at ${fmt(sel[0])}–${fmt(sel[1])}` : "type its location",
        () => (sel ? this.requestAdd() : this.clickPageButton(tools.add)),
        !(sel || tools.add),
      ),
      this.dropItem(
        "Find ORFs…",
        "both strands",
        () => this.clickPageButton(tools.orfs),
        !tools.orfs,
      ),
      this.dropItem(
        "Download GenBank",
        this.data?.unsaved
          ? "keeps what was changed here"
          : "for ApE, SnapGene, Benchling",
        () => this.clickPageButton(tools.genbank),
        !tools.genbank,
      ),
    ];
    if (tools.undo_label) {
      items.push(el("div", "abi-tv-menu-rule"));
      items.push(
        this.dropItem(tools.undo_label, "Ctrl+Z", () =>
          this.stepHistory(false),
        ),
      );
    }
    if (tools.redo_label) {
      if (!tools.undo_label) items.push(el("div", "abi-tv-menu-rule"));
      items.push(
        this.dropItem(tools.redo_label, "Ctrl+Shift+Z", () =>
          this.stepHistory(true),
        ),
      );
    }
    pop.replaceChildren(...items);
  }

  fillCopyMenu(pop) {
    const data = this.data;
    if (!data) return;
    const sel = this.selRange;
    const picked = sel ? null : this.selected;
    const bases = this.copyTarget() ?? data.sequence;
    const size = `${fmt(bases.length)} bp`;
    const name = sel
      ? `${data.name}:${sel[0]}-${sel[1]}`
      : picked
        ? `${picked.name} ${data.name}`
        : data.name;
    const items = [
      this.dropItem(
        sel
          ? "Copy selection"
          : picked
            ? `Copy ${picked.name}`
            : "Copy sequence",
        size,
        () => this.copy(bases, this.copyBtn),
      ),
      this.dropItem("Copy reverse complement", size, () =>
        this.copy(reverseComplement(bases), this.copyBtn),
      ),
      this.dropItem(
        "Copy FASTA",
        sel ? "the selection" : picked ? picked.name : "the whole sequence",
        () => this.copy(`>${name}\n${bases}\n`, this.copyBtn),
      ),
    ];
    if (picked)
      items.push(
        el("div", "abi-tv-menu-rule"),
        this.dropItem("Copy whole sequence", `${fmt(data.length)} bp`, () =>
          this.copy(data.sequence, this.copyBtn),
        ),
      );
    pop.replaceChildren(...items);
  }

  // ---- the circular map, popped out ------------------------------------------

  openModal() {
    if (!this.data || this.data.topology !== "circular") return;
    this.modalOpen = true;
    // Over the whole page, Streamlit's header too: the page's own stacking
    // keeps anything inside it under the header, so the map moves to the end
    // of the document while it is open, taking the theme's colours along.
    const style = getComputedStyle(this.root);
    for (let index = 0; index < style.length; index += 1) {
      const name = style[index];
      if (name.startsWith("--st-"))
        this.modalEl.style.setProperty(name, style.getPropertyValue(name));
    }
    document.body.appendChild(this.modalEl);
    this.modalEl.hidden = false;
    this.modalTitle.textContent = `${this.data.name} · ${fmt(this.data.length)} bp · circular`;
    this.renderModalMap();
    this.modalClose.focus({ preventScroll: true });
  }

  closeModal() {
    if (!this.modalOpen) return;
    this.modalOpen = false;
    this.modalEl.hidden = true;
    this.root.appendChild(this.modalEl);
    this.modalMap.replaceChildren();
    // Its view marker goes with it.
    this.viewMarkers = this.viewMarkers.filter(({ nodes }) =>
      nodes.every((node) => node.isConnected),
    );
    if (!this.popoutBtn.hidden) this.popoutBtn.focus({ preventScroll: true });
  }

  renderModalMap() {
    if (!this.modalOpen) return;
    this.viewMarkers = this.viewMarkers.filter(({ nodes }) =>
      nodes.every((node) => node.isConnected),
    );
    this.modalMap.replaceChildren(this.circularMap({ large: true }));
    this.drawViewMarker();
    this.markSelection();
  }

  showTab(tab) {
    prefs.bottomTab = tab;
    prefs.bottomOpen = true;
    savePrefs();
    this.applyTab();
    this.layoutPanes();
    this.markSelection();
  }

  toggleBottom() {
    prefs.bottomOpen = !prefs.bottomOpen;
    savePrefs();
    this.layoutPanes();
  }

  load(data) {
    const place = this.keptPlace(data);
    this.data = data;
    this.root.classList.toggle("abi-sv-mode-viewer", this.mode === "viewer");
    this.root.classList.toggle(
      "abi-sv-mode-features",
      this.mode === "features",
    );
    this.takeFeatures();
    const own = (feature) =>
      (feature && this.features.find((item) => item.id === feature.id)) || null;
    this.selected = own(place?.selected);
    this.translated = own(place?.translated);
    this.edgeAnchor = place?.anchor ?? null;
    this.edgeFocus = place?.focus ?? null;
    this.caretAtLineEnd = false;
    this.selRange = this.selected ? null : this.rangeBetweenEdges();
    this.selDrag = null;
    this.paintedSel = null;
    this.perLine = 0;
    if (!place) {
      this.lineTops = [];
      this.viewRange = null;
    }
    this.layout.classList.toggle(
      "abi-sv-circular",
      data.topology === "circular",
    );
    this.layout.classList.toggle("abi-sv-linear", data.topology !== "circular");
    this.layout.classList.toggle("abi-sv-plain", this.features.length === 0);
    this.renderTable();
    this.applyTab();
    this.renderSequence(true, place?.hold ?? null);
    this.renderMap();
    this.runFind(place?.hitIndex ?? -1);
    this.updateStatus();
    this.fitToWindow();
    if (place?.changed) {
      this.run.edge = null;
      this.revealEdge(this.edgeFocus);
    }
  }

  takeFeatures() {
    this.shownLength = Math.min(this.data.length, MAX_BASES);
    this.features = this.data.features.map((feature) => ({
      ...feature,
      textColour: feature.textColour ?? this.readableOn(feature.colour),
    }));
    this.assignLanes();
  }

  // What to keep when the same record comes back from a rerun: where the pane
  // is scrolled to, the caret or selected bases, and the picked feature. Shown
  // the other way round, all of it is mirrored. Null for another record.
  keptPlace(data) {
    const old = this.data;
    if (!old || this.mode !== "viewer" || old.record !== data.record)
      return null;
    const flipped = old.orientation !== data.orientation;
    if (flipped && old.length !== data.length) return null;
    // Other bases than it had: an edit undone, redone or refused.
    const changed = !flipped && old.sequence !== data.sequence;
    const caret = changed
      ? changedEdge(old.sequence, data.sequence, this.edgeFocus)
      : null;
    const length = data.length;
    if (flipped && this.shownLength !== length) return null;
    // The middle of the view stays in the middle when it is turned round.
    const [from, to, wrapped] = this.viewRange || [1, 1];
    const hold = this.capturePlace(
      flipped && !wrapped ? Math.floor((from + to) / 2) : null,
    );
    if (hold && flipped) hold.position = length + 1 - hold.position;
    const edge = (value) =>
      value === null || !flipped ? value : length - value;
    const keyOf = (feature, turn) =>
      JSON.stringify([
        feature.name,
        feature.type,
        turn && feature.strand ? -feature.strand : feature.strand,
        feature.parts.map(([a, b]) =>
          turn ? [length + 1 - b, length + 1 - a] : [a, b],
        ),
      ]);
    // Ids are places in the list, which a change can move: go by what the
    // feature is, then (its name was changed, say) by its place.
    const again = (feature) => {
      if (!feature) return null;
      const key = keyOf(feature, flipped);
      return (
        data.features.find((item) => keyOf(item, false) === key) ||
        (old.features.length === data.features.length
          ? data.features.find((item) => item.id === feature.id)
          : null) ||
        null
      );
    };
    const translated = again(this.translated);
    return {
      hold,
      changed,
      anchor: caret ?? edge(this.edgeAnchor),
      focus: caret ?? edge(this.edgeFocus),
      selected: changed ? null : again(this.selected),
      translated: translated?.translation ? translated : null,
      hitIndex: flipped ? -1 : this.hitIndex,
    };
  }

  // A feature picked in the dialog (viewer mode) or the one to highlight in
  // the dialog's table (features mode).
  applySelection(data) {
    if (this.mode === "features") {
      const id = Number.isInteger(data.selected_id) ? data.selected_id : null;
      if ((this.selected?.id ?? null) === id) return;
      this.selected =
        this.features.find((feature) => feature.id === id) || null;
      this.markSelection();
      return;
    }
    const request = data.select;
    if (!request || !Number.isInteger(request.id)) return;
    if (request.nonce === this.selectNonce) return;
    this.selectNonce = request.nonce;
    this.selectFeature(request.id, false);
    // Just added or changed: scroll only if none of it is in view.
    if (this.selected && !this.featureInView(this.selected))
      this.scrollToPosition(this.featureScrollStart(this.selected));
    // The dialog has gone and left the focus nowhere: the keys work on.
    if (document.activeElement === document.body)
      this.seqEl.focus({ preventScroll: true });
  }

  // Dark or light label text, whichever reads better on a feature's colour.
  readableOn(colour) {
    this.probe.style.color = "";
    this.probe.style.color = colour;
    const match = /rgba?\(([^)]+)\)/.exec(getComputedStyle(this.probe).color);
    if (!match) return "#1a1a1a";
    const [r, g, b] = match[1].split(/[\s,/]+/).map(Number);
    return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255 > 0.5
      ? "#1a1a1a"
      : "#ffffff";
  }

  // Rows for the sequence lines: features that overlap never share a lane.
  assignLanes() {
    const laneEnds = [];
    const ordered = [...this.features].sort(
      (a, b) => a.start - b.start || b.end - a.end,
    );
    for (const feature of ordered) {
      let lane = laneEnds.findIndex((end) => end < feature.start);
      if (lane < 0) lane = laneEnds.length;
      laneEnds[lane] = feature.end;
      feature.lane = lane;
    }
  }

  // Positions of a feature in reading order, after its codon start offset.
  codingPositions(feature) {
    const positions = [];
    for (const [a, b] of feature.parts) {
      if (feature.strand !== -1)
        for (let p = a; p <= b; p += 1) positions.push(p);
      else for (let p = b; p >= a; p -= 1) positions.push(p);
    }
    return positions.slice((feature.translation?.codon_start || 1) - 1);
  }

  featureDna(feature) {
    const sequence = this.data.sequence;
    return feature.parts
      .map(([a, b]) => {
        const piece = sequence.slice(a - 1, b);
        return feature.strand === -1 ? reverseComplement(piece) : piece;
      })
      .join("");
  }

  // ---- table ------------------------------------------------------------

  renderTable() {
    const rows = this.features.map((feature) => {
      const row = el("tr");
      row.tabIndex = 0;
      row.dataset.feature = String(feature.id);
      const name = el("td");
      const swatch = el("span", "abi-sv-swatch");
      swatch.style.background = feature.colour;
      name.append(swatch, feature.name);
      row.append(
        name,
        el("td", "", feature.type.replaceAll("_", " ")),
        el("td", "abi-sv-num", locationText(feature)),
        el("td", "abi-sv-center", directionArrow(feature.strand)),
        el("td", "abi-sv-num abi-sv-right", fmt(feature.length)),
        el(
          "td",
          "abi-sv-num abi-sv-right",
          feature.translation
            ? `${fmt(feature.translation.amino_acids)} aa`
            : "",
        ),
      );
      return row;
    });
    this.tableBody.replaceChildren(...rows);
  }

  // ---- sequence lines -----------------------------------------------------

  charWidth() {
    const style = getComputedStyle(this.seqEl);
    this.probe.style.fontFamily = style.fontFamily;
    this.probe.style.fontSize = style.fontSize;
    this.baseFontPx = parseFloat(style.fontSize) || 13;
    this.probe.textContent = "ACGTACGTAC";
    const width = this.probe.getBoundingClientRect().width / 10;
    this.probe.textContent = "";
    return width || 8;
  }

  // hold (see capturePlace) is what stays put on screen as the lines change.
  renderSequence(force, hold = this.capturePlace()) {
    const data = this.data;
    if (!data || this.mode !== "viewer") return;
    const natural = this.charWidth();
    const digits = fmt(this.shownLength).length;
    const available = (this.seqEl.clientWidth || 800) - 28;
    // Fit: the whole sequence in the width of one line.
    this.fitPx = clamp(
      this.bodyWidth() / this.shownLength,
      MIN_ZOOM_PX,
      natural,
    );
    const wanted = prefs.zoom === "fit" ? this.fitPx : (prefs.zoom ?? natural);
    const charW = clamp(wanted, this.fitPx, natural);
    this.charW = charW;
    this.letters = charW >= natural - 0.01;
    this.seqEl.style.setProperty("--abi-sv-ch", `${charW}px`);
    let perLine;
    if (this.letters) {
      perLine = clamp(
        Math.floor((available / charW - digits - 5) / 10) * 10,
        10,
        200,
      );
    } else {
      const room = Math.floor(this.bodyWidth() / charW);
      perLine =
        room >= this.shownLength
          ? this.shownLength
          : Math.max(10, Math.floor(room / 10) * 10);
    }
    this.updateZoom();
    if (!force && perLine === this.perLine && charW === this.drawnCh) return;
    this.perLine = perLine;
    this.drawnCh = charW;

    const translated = this.translated;
    const coding =
      translated && prefs.translation && this.letters
        ? this.codonsByLine(translated)
        : null;
    const lineCount = Math.ceil(this.shownLength / perLine);
    const segmentsByLine = Array.from({ length: lineCount }, () => []);
    if (prefs.features) {
      for (const feature of this.features) {
        const first = Math.floor((feature.start - 1) / perLine);
        const last = Math.min(
          lineCount - 1,
          Math.floor((feature.end - 1) / perLine),
        );
        for (let line = first; line <= last; line += 1)
          segmentsByLine[line].push(feature);
      }
    }
    const hitsByLine = new Map();
    this.hits.forEach(([a, b], index) => {
      for (
        let line = Math.floor((a - 1) / perLine);
        line <= Math.floor((b - 1) / perLine) && line < lineCount;
        line += 1
      ) {
        if (!hitsByLine.has(line)) hitsByLine.set(line, []);
        hitsByLine.get(line).push([a, b, index]);
      }
    });

    // One copy of the lines (a lap); a circular record's loop adds two more.
    const fragment = el("div", "abi-sv-lap");
    for (let line = 0; line < lineCount; line += 1) {
      fragment.appendChild(
        this.buildLine(line, {
          digits,
          features: segmentsByLine[line],
          codons: coding?.get(line),
          hits: hitsByLine.get(line),
        }),
      );
    }
    if (data.length > this.shownLength) {
      fragment.appendChild(
        el(
          "div",
          "abi-sv-truncated",
          `Showing the first ${fmt(this.shownLength)} of ${fmt(data.length)} bases.`,
        ),
      );
    } else if (data.topology === "circular") {
      // Where the sequence joins its start again.
      fragment.appendChild(
        el("div", "abi-sv-origin", `↻ origin · ${fmt(data.length)} joins 1`),
      );
    }
    this.lap = fragment;
    this.looping = false;
    this.seqEl.replaceChildren(fragment);
    this.setupLoop(hold, true);
    this.drawStrips();
    // The selected bases survive a redraw (a feature picked, a search).
    this.paintedSel = null;
    this.paintSelection();
    this.paintCaret();
  }

  // The line of a position (default: the first line in view) and how far down
  // the pane it is, to put it back there after the lines are drawn again.
  capturePlace(position = null) {
    if (!this.lineTops.length || !this.perLine || !this.viewRange) return null;
    const at = position ?? this.viewRange[0];
    const line = clamp(
      Math.floor((at - 1) / this.perLine),
      0,
      this.lineTops.length - 1,
    );
    let offset = this.lineTops[line] - this.seqEl.scrollTop;
    // With the loop, the copy of the line nearest the top of the view.
    if (this.looping && this.lapHeight > 0) {
      const lap = this.lapHeight;
      offset = [offset - lap, offset, offset + lap].reduce((best, option) =>
        Math.abs(option) < Math.abs(best) ? option : best,
      );
    }
    return { position: at, offset };
  }

  restorePlace({ position, offset }) {
    const line = clamp(
      Math.floor((position - 1) / this.perLine),
      0,
      this.lineTops.length - 1,
    );
    this.seqEl.scrollTop = this.lineTops[line] - offset;
    this.wrapScroll();
  }

  // Whether a line in view holds any of a feature's bases.
  featureInView(feature) {
    if (!this.viewRange) return false;
    const [from, to, wrapped] = this.viewRange;
    const overlaps = (a, b) =>
      wrapped ? b >= from || a <= to : a <= to && b >= from;
    return feature.parts.some(([a, b]) => overlaps(a, b));
  }

  // ---- the circular loop ----------------------------------------------------

  // A circular record loops (when it doesn't fit in the pane): a copy of the
  // lines above and below, and the scroll kept in the middle copy, so the
  // pane scrolls on past either end.
  canLoop() {
    const data = this.data;
    return (
      this.mode === "viewer" &&
      data?.topology === "circular" &&
      this.letters !== false &&
      data.length <= LOOP_MAX_BASES &&
      this.shownLength === data.length
    );
  }

  setupLoop(hold = this.capturePlace(), rendered = false) {
    if (!this.lap || !this.lap.isConnected) return;
    const want =
      this.canLoop() && this.lap.offsetHeight > this.seqEl.clientHeight;
    if (want !== this.looping) {
      for (const copy of this.seqEl.querySelectorAll(".abi-sv-lap-copy"))
        copy.remove();
      if (want) {
        for (const before of [true, false]) {
          const copy = this.lap.cloneNode(true);
          copy.classList.add("abi-sv-lap-copy");
          copy.setAttribute("aria-hidden", "true");
          if (before) this.seqEl.insertBefore(copy, this.lap);
          else this.seqEl.appendChild(copy);
        }
      }
      this.looping = want;
      rendered = true;
      if (this.data) this.updateStatus();
    }
    this.lapTop = this.lap.offsetTop;
    this.lapHeight = this.lap.offsetHeight;
    // The origin row ends the lap: a view starting there starts at 1.
    const origin = this.lap.querySelector(".abi-sv-origin");
    this.originTop = origin ? origin.offsetTop : null;
    this.lineTops = [...this.lap.querySelectorAll(".abi-sv-line")].map(
      (node) => node.offsetTop,
    );
    if (rendered) {
      if (hold) this.restorePlace(hold);
      // Opening a looping record: its start, with the origin just above.
      else if (this.looping && this.originTop !== null)
        this.seqEl.scrollTop = this.originTop - this.lapHeight - 4;
    }
    this.updateViewRange();
  }

  // Keep the scroll in the middle copy: the copies are the same, so the jump
  // by one lap doesn't show.
  wrapScroll() {
    if (!this.looping || this.lapHeight <= 0) return;
    const top = this.seqEl.scrollTop;
    const lap = this.lapHeight;
    if (top < this.lapTop - lap / 2) this.seqEl.scrollTop = top + lap;
    else if (top >= this.lapTop + lap / 2) this.seqEl.scrollTop = top - lap;
  }

  onScroll() {
    this.closeMenu();
    this.drawStrips();
    // Not while bases are being selected: the drag keeps to one copy of the
    // lines, and wraps when it ends.
    if (this.looping && !this.selDrag) {
      // Not while a smooth scroll is on its way: after it.
      clearTimeout(this.settleTimer);
      if (performance.now() > this.smoothUntil) this.wrapScroll();
      else
        this.settleTimer = setTimeout(() => {
          this.wrapScroll();
          this.updateViewRange();
        }, 160);
    }
    this.updateViewRange();
  }

  // ---- zoom ---------------------------------------------------------------

  // The room a line's bases have, beside the line number.
  bodyWidth() {
    const digits = fmt(this.shownLength).length;
    return Math.max(
      80,
      (this.seqEl.clientWidth || 800) - 28 - (digits + 5) * this.charWidth(),
    );
  }

  // A line's bases, where they are too small to read: drawn as they come into
  // view (see drawStrips), so that zooming out stays quick.
  stripFor(start, end) {
    const strip = el("canvas", "abi-sv-bases abi-sv-strip");
    strip.dataset.from = String(start);
    strip.dataset.to = String(end);
    strip.style.width = `calc(var(--abi-sv-ch) * ${end - start + 1})`;
    strip.style.height = `${ROW.bases}px`;
    return strip;
  }

  drawStrips() {
    if (this.letters || !this.lap) return;
    const top = this.seqEl.scrollTop - this.seqEl.clientHeight;
    const bottom = this.seqEl.scrollTop + this.seqEl.clientHeight * 2;
    for (const strip of this.seqEl.querySelectorAll(".abi-sv-strip")) {
      if (strip.dataset.drawn === "1") continue;
      const row = strip.closest(".abi-sv-line");
      if (!row) continue;
      if (row.offsetTop + row.offsetHeight < top || row.offsetTop > bottom)
        continue;
      this.drawStrip(strip);
    }
  }

  drawStrip(strip) {
    const width = strip.offsetWidth;
    const ctx = width ? strip.getContext("2d") : null;
    if (!ctx) return;
    const ratio = Math.min(2, window.devicePixelRatio || 1);
    strip.width = Math.max(1, Math.round(width * ratio));
    strip.height = Math.round(ROW.bases * ratio);
    strip.dataset.drawn = "1";
    ctx.scale(ratio, ratio);
    const from = Number(strip.dataset.from);
    const to = Number(strip.dataset.to);
    const px = this.charW;
    const height = ROW.bases - 6;
    const sequence = this.data.sequence;
    if (px < MIN_BLOCK_PX) {
      // Finer than a line: one bar for the lot.
      ctx.globalAlpha = 0.45;
      ctx.fillStyle = OTHER_FILL;
      ctx.fillRect(0, 3, width, height);
      return;
    }
    const natural = this.charWidth();
    if (px >= natural * STRIP_LETTER_SHARE) {
      const style = getComputedStyle(this.seqEl);
      ctx.font = `${(px / natural) * this.baseFontPx}px ${style.fontFamily}`;
      ctx.fillStyle = style.color;
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      for (let at = from; at <= to; at += 1)
        ctx.fillText(sequence[at - 1], (at - from + 0.5) * px, ROW.bases / 2);
      return;
    }
    ctx.globalAlpha = 0.6;
    for (let at = from; at <= to; at += 1) {
      ctx.fillStyle = BASE_FILL[sequence[at - 1]] || OTHER_FILL;
      ctx.fillRect((at - from) * px, 3, Math.max(1, px - 0.2), height);
    }
  }

  // The base in the middle of the view: what stays put while zooming.
  middlePosition() {
    const [from, to] = this.viewRange || [1, 1];
    return clamp(Math.floor((from + to) / 2), 1, this.shownLength);
  }

  setZoom(value, at = null) {
    const place = this.capturePlace(at ?? this.middlePosition());
    prefs.zoom = value;
    savePrefs();
    this.renderSequence(true, place);
    this.updateStatus();
  }

  zoomBy(factor, at = null) {
    const natural = this.charWidth();
    const next = clamp(
      (this.charW || natural) * factor,
      this.fitPx ?? MIN_ZOOM_PX,
      natural,
    );
    this.setZoom(next >= natural - 0.01 ? null : next, at);
  }

  selectionRange() {
    if (this.selRange) return this.selRange;
    return this.selected ? [this.selected.start, this.selected.end] : null;
  }

  zoomToSelection() {
    const range = this.selectionRange();
    if (!range) return;
    const natural = this.charWidth();
    const px = clamp(
      this.bodyWidth() / Math.max(1, range[1] - range[0] + 1),
      this.fitPx ?? MIN_ZOOM_PX,
      natural,
    );
    this.setZoom(px >= natural - 0.01 ? null : px, range[0]);
    this.revealPosition(range[0]);
  }

  atFit() {
    return prefs.zoom === "fit" || this.charW <= (this.fitPx ?? 0) + 0.001;
  }

  updateZoom() {
    this.zoomGroup.hidden = !(this.mode === "viewer" && this.data);
    if (this.zoomGroup.hidden) return;
    const natural = this.charWidth();
    this.zoomLabel.textContent = this.atFit()
      ? "Fit ▾"
      : `${Math.round((this.charW / natural) * 100)}% ▾`;
    this.zoomOutBtn.disabled = this.atFit();
    this.zoomInBtn.disabled = this.charW >= natural - 0.01;
  }

  fillZoomMenu(pop) {
    const range = this.selectionRange();
    pop.replaceChildren(
      this.dropItem(
        "Fit the whole sequence",
        `${fmt(this.shownLength)} bp`,
        () => this.setZoom("fit"),
        this.atFit(),
      ),
      this.dropItem(
        "Zoom to the selection",
        range ? `${fmt(range[1] - range[0] + 1)} bp` : "nothing selected",
        () => this.zoomToSelection(),
        !range,
      ),
      this.dropItem(
        "100%",
        "the letters",
        () => this.setZoom(null),
        this.letters,
      ),
    );
  }

  // Codon boxes and amino-acid letters of the selected CDS, grouped by line.
  codonsByLine(feature) {
    const perLine = this.perLine;
    const positions = this.codingPositions(feature);
    const protein = feature.translation.protein;
    const byLine = new Map();
    const push = (line, key, value) => {
      if (!byLine.has(line)) byLine.set(line, { boxes: [], letters: [] });
      byLine.get(line)[key].push(value);
    };
    for (let k = 0; k < protein.length; k += 1) {
      const codon = positions.slice(3 * k, 3 * k + 3);
      if (codon.length < 3) break;
      const sorted = [...codon].sort((a, b) => a - b);
      // A codon split by an intron or a line break becomes several boxes.
      let runStart = sorted[0];
      let previous = sorted[0];
      const flush = (end) => {
        const line = Math.floor((runStart - 1) / perLine);
        push(line, "boxes", { a: runStart, b: end, shade: k % 2 });
      };
      for (const position of sorted.slice(1)) {
        const sameLine =
          Math.floor((position - 1) / perLine) ===
          Math.floor((previous - 1) / perLine);
        if (position !== previous + 1 || !sameLine) {
          flush(previous);
          runStart = position;
        }
        previous = position;
      }
      flush(previous);
      push(Math.floor((codon[1] - 1) / perLine), "letters", {
        position: codon[1],
        letter: protein[k],
      });
    }
    return byLine;
  }

  buildLine(line, { digits, features, codons, hits }) {
    const data = this.data;
    const perLine = this.perLine;
    const start = line * perLine + 1;
    const end = Math.min(this.shownLength, start + perLine - 1);
    // Offsets use the monospace character width in px (--abi-sv-ch), because
    // "ch" would mean something different in the labels' own fonts.
    const ch = (position) => `calc(var(--abi-sv-ch) * ${position - start})`;
    const width = (a, b) => `calc(var(--abi-sv-ch) * ${b - a + 1})`;

    const row = el("div", "abi-sv-line");
    const number = el("span", "abi-sv-ln", fmt(start));
    number.style.width = `${digits + 1}ch`;
    const body = el("div", "abi-sv-body");
    body.style.width = `calc(var(--abi-sv-ch) * ${perLine})`;
    row.append(number, body);

    const step = this.letters ? 10 : tickStepFor(this.charW);
    for (let tick = Math.ceil(start / step) * step; tick <= end; tick += step) {
      const label = el("span", "abi-sv-tick", fmt(tick));
      label.style.left = ch(tick);
      body.appendChild(label);
    }

    let y = ROW.ruler + 2;
    for (const [a, b, index] of hits || []) {
      const mark = el(
        "span",
        index === this.hitIndex
          ? "abi-sv-hit abi-sv-hit-current"
          : "abi-sv-hit",
      );
      const from = Math.max(a, start);
      const to = Math.min(b, end);
      mark.style.cssText = `top:${y}px;left:${ch(from)};width:${width(from, to)}`;
      body.appendChild(mark);
    }
    const bases = this.letters
      ? el("div", "abi-sv-bases", data.sequence.slice(start - 1, end))
      : this.stripFor(start, end);
    bases.dataset.start = String(start);
    bases.style.top = `${y}px`;
    body.appendChild(bases);
    // What was typed here, underlined, and a bar where bases were deleted.
    for (const [a, b] of data.typed || []) {
      const from = Math.max(a, start);
      const to = Math.min(b, end);
      if (from > to) continue;
      const mark = el("span", "abi-sv-typed");
      mark.style.cssText = `top:${y + ROW.bases - 3}px;left:${ch(from)};width:${width(from, to)}`;
      body.appendChild(mark);
    }
    for (const cut of data.cuts || []) {
      const last = cut === this.shownLength && cut === end;
      if (!(cut >= start - 1 && cut < end) && !last) continue;
      const mark = el("span", "abi-sv-cut");
      mark.title = "Bases were deleted here";
      mark.style.cssText = `top:${y}px;left:${ch(cut + 1)};height:${ROW.bases}px`;
      body.appendChild(mark);
    }
    y += ROW.bases;

    if (prefs.bothStrands && this.letters) {
      const other = el(
        "div",
        "abi-sv-complement",
        complement(data.sequence.slice(start - 1, end)),
      );
      other.style.top = `${y}px`;
      body.appendChild(other);
      y += ROW.bases;
    }

    if (codons) {
      for (const { a, b, shade } of codons.boxes) {
        const box = el("span", `abi-sv-codon abi-sv-codon-${shade}`);
        box.style.cssText = `top:${y + 1}px;left:${ch(a)};width:${width(a, b)}`;
        body.appendChild(box);
      }
      for (const { position, letter } of codons.letters) {
        const amino = el("span", "abi-sv-aa", letter);
        amino.style.cssText = `top:${y + 1}px;left:${ch(position)}`;
        body.appendChild(amino);
      }
      y += ROW.bases;
    }

    const lanes = [...new Set(features.map((feature) => feature.lane))].sort(
      (a, b) => a - b,
    );
    y += 2;
    for (const feature of features) {
      const top = y + lanes.indexOf(feature.lane) * ROW.feature;
      this.appendFeature(body, feature, { start, end, top, ch, width });
    }
    y += lanes.length * ROW.feature;

    row.style.height = `${y + ROW.pad}px`;
    return row;
  }

  appendFeature(body, feature, { start, end, top, ch, width }) {
    const parts = [...feature.parts].sort((a, b) => a[0] - b[0]);
    const last = feature.parts[feature.parts.length - 1];
    const tip = feature.strand === 1 ? last[1] : last[0];
    const selected = this.selected?.id === feature.id;

    for (let k = 0; k < parts.length - 1; k += 1) {
      const from = Math.max(parts[k][1] + 1, start);
      const to = Math.min(parts[k + 1][0] - 1, end);
      if (from > to) continue;
      const link = el("span", "abi-sv-link");
      link.style.cssText = `top:${top + 8}px;left:${ch(from)};width:${width(from, to)};background:${feature.colour}`;
      body.appendChild(link);
    }

    const visible = parts
      .map(([a, b]) => [Math.max(a, start), Math.min(b, end), a, b])
      .filter(([a, b]) => a <= b);
    visible.forEach(([a, b], index) => {
      const bar = el("span", "abi-sv-feat");
      bar.dataset.feature = String(feature.id);
      bar.title = `${feature.name} · ${feature.type.replaceAll("_", " ")} · ${locationText(feature)}`;
      const length = b - a + 1;
      const pointsRight = feature.strand === 1 && b === tip && length >= 2;
      const pointsLeft = feature.strand === -1 && a === tip && length >= 2;
      if (pointsRight) bar.classList.add("abi-sv-feat-right");
      if (pointsLeft) bar.classList.add("abi-sv-feat-left");
      if (selected) bar.classList.add("abi-sv-feat-selected");
      bar.style.cssText = `top:${top}px;left:${ch(a)};width:${width(a, b)};background:${feature.colour};color:${feature.textColour}`;
      const fits = this.labelFits(feature, length);
      if (index === 0 && fits) {
        bar.textContent = feature.name;
      } else if (
        index === visible.length - 1 &&
        !visible.some(([x, z]) => this.labelFits(feature, z - x + 1))
      ) {
        const outside = el("span", "abi-sv-feat-label", feature.name);
        outside.dataset.feature = String(feature.id);
        outside.style.cssText = `top:${top}px;left:${ch(b + 1)}`;
        body.appendChild(outside);
      }
      body.appendChild(bar);
    });
  }

  // Whether a feature's name fits on a bar that many bases wide.
  labelFits(feature, bases) {
    return bases * this.charW >= feature.name.length * 7 + 12;
  }

  scrollToPosition(position, smooth = true) {
    if (!this.lineTops.length) return;
    const line = clamp(
      Math.floor((position - 1) / this.perLine),
      0,
      this.lineTops.length - 1,
    );
    let top = Math.max(0, this.lineTops[line] - 8);
    if (this.looping) {
      // The copy of that line nearest to where the pane is now.
      const now = this.seqEl.scrollTop;
      top = [top - this.lapHeight, top, top + this.lapHeight].reduce(
        (best, option) =>
          Math.abs(option - now) < Math.abs(best - now) ? option : best,
      );
      // No wrapping while it glides there (that would stop it): after it.
      if (smooth) this.smoothUntil = performance.now() + 1500;
    }
    this.seqEl.scrollTo({ top, behavior: smooth ? "smooth" : "auto" });
  }

  // The positions in view: [from, to], or [from, to, true] when the view runs
  // past the end of a looping record into its start.
  updateViewRange() {
    if (!this.lineTops.length) return;
    let top = this.seqEl.scrollTop;
    if (this.looping && this.lapHeight > 0) {
      const lap = this.lapHeight;
      top = this.lapTop + ((((top - this.lapTop) % lap) + lap) % lap);
      // Past the last line, in the origin row: the view starts at 1.
      if (this.originTop !== null && top >= this.originTop - 4) top -= lap;
    }
    const bottom = top + this.seqEl.clientHeight;
    const tops = this.lineTops;
    let first = 0;
    while (first + 1 < tops.length && tops[first + 1] <= top + 4) first += 1;
    const lapEnd = this.lapTop + this.lapHeight;
    const wraps = this.looping && bottom > lapEnd;
    const until = wraps ? bottom - this.lapHeight : bottom;
    let last = wraps ? 0 : first;
    while (last + 1 < tops.length && tops[last + 1] < until) last += 1;
    const from = first * this.perLine + 1;
    const to = Math.min(this.shownLength, (last + 1) * this.perLine);
    this.viewRange = wraps && to < from ? [from, to, true] : [from, to];
    if (wraps && to >= from) this.viewRange = [1, this.shownLength];
    this.drawViewMarker();
  }

  // ---- map ----------------------------------------------------------------

  // The viewer always gets the linear overview (for a circular record too);
  // the dialog gets the circular map, and no map for a linear record.
  renderMap() {
    const data = this.data;
    this.viewMarkers = [];
    let map = null;
    if (this.mode === "viewer")
      map = this.panes ? this.stripMap() : this.linearMap();
    else if (data.topology === "circular") map = this.circularMap();
    if (map) this.mapEl.replaceChildren(map);
    else this.mapEl.replaceChildren();
    // Panes: the circular map is a tab of its own.
    if (this.panes && this.mode === "viewer" && data.topology === "circular")
      this.circEl.replaceChildren(this.circularMap());
    else this.circEl.replaceChildren();
    if (this.modalOpen) {
      if (data.topology === "circular")
        this.modalMap.replaceChildren(this.circularMap({ large: true }));
      else this.closeModal();
    }
    this.drawViewMarker();
    this.markSelection();
  }

  // The strip above the sequence: the whole record in about 32 px, the
  // features on one lane, and a box for the part you are looking at. The
  // ruler is left out but for the two ends, because every line of the
  // sequence carries one.
  stripMap() {
    const data = this.data;
    const root = svg("svg", {
      viewBox: `0 0 ${LINEAR.width} ${STRIP.height}`,
      role: "img",
      "aria-label": `Map of ${data.name}. Drag the box to move through the sequence, its edges to zoom.`,
    });
    // Two boxes: the view of a looping record can run past its end.
    const markers = [0, 1].map(() =>
      svg("rect", {
        class: "abi-sv-view",
        y: 1,
        height: STRIP.height - 2,
        rx: 4,
      }),
    );
    this.viewMarkers.push({ kind: "linear", nodes: markers });
    root.append(...markers);
    root.appendChild(
      svg("line", {
        x1: LINEAR.margin,
        y1: STRIP.bone,
        x2: LINEAR.width - LINEAR.margin,
        y2: STRIP.bone,
        class: "abi-sv-backbone",
      }),
    );
    for (const [x, anchor, text] of [
      [LINEAR.margin, "start", "1"],
      [LINEAR.width - LINEAR.margin, "end", `${fmt(data.length)} bp`],
    ])
      root.appendChild(
        svg(
          "text",
          { x, y: STRIP.text, class: "abi-sv-ticktext", "text-anchor": anchor },
          text,
        ),
      );
    // Longest first, so a feature inside another is drawn over it.
    const order = [...this.features].sort(
      (a, b) => b.end - b.start - (a.end - a.start),
    );
    for (const feature of order) {
      const group = svg("g", {
        class: "abi-sv-mapfeat",
        "data-feature": feature.id,
      });
      group.appendChild(
        svg("title", {}, `${feature.name} (${locationText(feature)})`),
      );
      // The widest part carries the name, so that a feature across the
      // origin does not write its name over the whole strip.
      let widest = null;
      for (const [from, to] of feature.parts) {
        const x0 = this.linearX(from);
        const width = Math.max(2, this.linearX(to + 1) - x0);
        group.appendChild(
          svg("rect", {
            x: x0,
            y: STRIP.feature,
            width,
            height: STRIP.featureHeight,
            rx: 2,
            fill: feature.colour,
          }),
        );
        if (!widest || width > widest[1]) widest = [x0, width];
      }
      if (widest && widest[1] >= feature.name.length * 6.6 + 18)
        group.appendChild(
          svg(
            "text",
            {
              x: widest[0] + 5,
              y: STRIP.featureText,
              class: "abi-sv-barlabel",
              fill: feature.textColour,
            },
            feature.name,
          ),
        );
      root.appendChild(group);
    }
    return root;
  }

  // One step of a drag of the strip (see the pointer handlers).
  dragStrip() {
    const drag = this.stripDrag;
    if (!drag || !this.data) return;
    const at = drag.last;
    if (drag.mode === "move") {
      this.scrollToPosition(
        clamp(at - drag.offset, 1, this.shownLength),
        false,
      );
      return;
    }
    // An edge: the other one stays put, and the box's width sets the zoom.
    // A line is as tall whatever the zoom, so the bases in view go as one
    // over the pixels a base gets, and the two scale together.
    const [from, to] = this.viewRange;
    const anchor = drag.mode === "left" ? to : from;
    const wanted = Math.max(MIN_ZOOM_BASES, Math.abs(anchor - at) + 1);
    const natural = this.charWidth();
    const px = clamp(
      this.charW * ((to - from + 1) / wanted),
      this.fitPx ?? MIN_ZOOM_PX,
      natural,
    );
    const first = clamp(Math.min(anchor, at), 1, this.shownLength);
    this.setZoom(px >= natural - 0.01 ? null : px, first);
    this.scrollToPosition(first, false);
  }

  // Only the dialog draws a circular map; the viewer's overview is linear.
  showsCircularMap() {
    return this.mode === "features" && this.data?.topology === "circular";
  }

  angle(position) {
    return (2 * Math.PI * (position - 1)) / this.data.length - Math.PI / 2;
  }

  point(radius, angle) {
    return [
      CIRCLE.cx + radius * Math.cos(angle),
      CIRCLE.cy + radius * Math.sin(angle),
    ];
  }

  arcPath(radius, from, to) {
    const [x0, y0] = this.point(radius, from);
    const [x1, y1] = this.point(radius, to);
    const large = to - from > Math.PI ? 1 : 0;
    return `M${x0.toFixed(1)},${y0.toFixed(1)} A${radius},${radius} 0 ${large} 1 ${x1.toFixed(1)},${y1.toFixed(1)}`;
  }

  // The popped-out map (large) has room at the sides for longer labels, and
  // labels more features in smaller type.
  circularMap({ large = false } = {}) {
    const data = this.data;
    const pad = large ? CIRCLE_LARGE.pad : 0;
    const root = svg("svg", {
      viewBox: `${-pad} 0 ${CIRCLE.width + 2 * pad} ${CIRCLE.height}`,
      class: large ? "abi-sv-circle-large" : "",
      role: "img",
      "aria-label": `Circular map of ${data.name}`,
    });
    const marker = svg("path", { class: "abi-sv-view" });
    this.viewMarkers.push({ kind: "circular", nodes: [marker] });
    root.appendChild(marker);
    root.appendChild(
      svg("circle", {
        cx: CIRCLE.cx,
        cy: CIRCLE.cy,
        r: CIRCLE.r,
        class: "abi-sv-backbone",
      }),
    );
    const step = niceStep(data.length, 5);
    for (let tick = 0; tick < data.length; tick += step) {
      const angle = this.angle(tick + 1);
      const [x0, y0] = this.point(CIRCLE.r - 9, angle);
      const [x1, y1] = this.point(CIRCLE.r - 15, angle);
      root.appendChild(
        svg("line", {
          x1: x0,
          y1: y0,
          x2: x1,
          y2: y1,
          class: "abi-sv-tickline",
        }),
      );
      if (tick > 0) {
        const [tx, ty] = this.point(CIRCLE.r - 30, angle);
        root.appendChild(
          svg(
            "text",
            {
              x: tx,
              y: ty + 3,
              class: "abi-sv-ticktext",
              "text-anchor": "middle",
            },
            fmt(tick),
          ),
        );
      }
    }

    // Rings: the longest features sit on the backbone, shorter ones inside.
    const ringEnds = [];
    const byLength = [...this.features].sort((a, b) => b.length - a.length);
    for (const feature of byLength) {
      const from = this.angle(feature.start);
      const to = this.angle(feature.end + 1);
      let ring = ringEnds.findIndex((spans) =>
        spans.every(([a, b]) => to < a - 0.02 || from > b + 0.02),
      );
      if (ring < 0) {
        ring = Math.min(ringEnds.length, 4);
        if (!ringEnds[ring]) ringEnds[ring] = [];
      }
      ringEnds[ring].push([from, to]);
      feature.ring = ring;
    }
    for (const feature of [...byLength].reverse()) {
      const radius = CIRCLE.r - feature.ring * 17;
      const thickness = feature.ring === 0 ? 13 : 10;
      const group = svg("g", {
        class: "abi-sv-mapfeat",
        "data-feature": feature.id,
      });
      group.appendChild(
        svg("title", {}, `${feature.name} (${locationText(feature)})`),
      );
      const last = feature.parts[feature.parts.length - 1];
      for (const part of feature.parts) {
        let from = this.angle(part[0]);
        let to = this.angle(part[1] + 1);
        const span = to - from;
        const head =
          part === last && span > 0.05 ? Math.min(span * 0.35, 0.09) : 0;
        if (head && feature.strand === 1) to -= head;
        if (head && feature.strand === -1) from += head;
        group.appendChild(
          svg("path", {
            d: this.arcPath(radius, from, Math.max(to, from + 0.004)),
            fill: "none",
            stroke: feature.colour,
            "stroke-width": thickness,
            class: "abi-sv-arc",
          }),
        );
        if (head) {
          const base = feature.strand === 1 ? to : from;
          const tip = feature.strand === 1 ? to + head : from - head;
          const [ax, ay] = this.point(radius + thickness * 0.9, base);
          const [bx, by] = this.point(radius - thickness * 0.9, base);
          const [cx, cy] = this.point(radius, tip);
          group.appendChild(
            svg("path", {
              d: `M${ax.toFixed(1)},${ay.toFixed(1)} L${cx.toFixed(1)},${cy.toFixed(1)} L${bx.toFixed(1)},${by.toFixed(1)} Z`,
              fill: feature.colour,
            }),
          );
        }
      }
      root.appendChild(group);
    }

    // Labels for the larger features, spread so they do not collide.
    const labelled = byLength
      .filter(
        (feature) =>
          feature.length / data.length >=
            (large ? CIRCLE_LARGE.minShare : 0.012) ||
          ["CDS", "gene"].includes(feature.type),
      )
      .slice(0, large ? CIRCLE_LARGE.labels : 16)
      .map((feature) => ({
        feature,
        angle: (this.angle(feature.start) + this.angle(feature.end + 1)) / 2,
      }))
      .sort((a, b) => a.angle - b.angle);
    let previous = -Infinity;
    for (const label of labelled) {
      label.angle = Math.max(
        label.angle,
        previous + (large ? CIRCLE_LARGE.spacing : 0.2),
      );
      previous = label.angle;
      const [x0, y0] = this.point(CIRCLE.r + 14, label.angle);
      const [x1, y1] = this.point(CIRCLE.r + 28, label.angle);
      const [tx, ty] = this.point(CIRCLE.r + 34, label.angle);
      const cosine = Math.cos(label.angle);
      root.appendChild(
        svg("line", {
          x1: x0,
          y1: y0,
          x2: x1,
          y2: y1,
          class: "abi-sv-tickline",
        }),
      );
      const text = svg(
        "text",
        {
          x: tx,
          y: ty + 4,
          class: "abi-sv-maplabel",
          "data-feature": label.feature.id,
          "text-anchor":
            cosine > 0.15 ? "start" : cosine < -0.15 ? "end" : "middle",
        },
        label.feature.name.length > (large ? CIRCLE_LARGE.chars : 24)
          ? `${label.feature.name.slice(0, (large ? CIRCLE_LARGE.chars : 24) - 1)}…`
          : label.feature.name,
      );
      root.appendChild(text);
    }
    root.appendChild(
      svg(
        "text",
        {
          x: CIRCLE.cx,
          y: CIRCLE.cy - 4,
          class: "abi-sv-mapname",
          "text-anchor": "middle",
        },
        data.name.length > 20 ? `${data.name.slice(0, 19)}…` : data.name,
      ),
    );
    root.appendChild(
      svg(
        "text",
        {
          x: CIRCLE.cx,
          y: CIRCLE.cy + 18,
          class: "abi-sv-mapsize",
          "text-anchor": "middle",
        },
        `${fmt(data.length)} bp`,
      ),
    );
    return root;
  }

  linearX(position) {
    const usable = LINEAR.width - 2 * LINEAR.margin;
    return (
      LINEAR.margin +
      ((position - 1) / Math.max(1, this.data.length - 1)) * usable
    );
  }

  // Pack features into rows in pixel space. With labels beside the bars that
  // are too short to hold one, unless that takes more than MAX_LABEL_ROWS rows:
  // then short features show a bar only (name on hover and in the dialog).
  packLinear(withOutsideLabels) {
    const rowEnds = [];
    const placed = [...this.features]
      .sort((a, b) => a.start - b.start || b.end - a.end)
      .map((feature) => {
        const x0 = this.linearX(feature.start);
        const x1 = Math.max(x0 + 3, this.linearX(feature.end + 1));
        const labelWidth = Math.min(feature.name.length, 28) * 6.6 + 10;
        const inside = x1 - x0 >= labelWidth + 8;
        const outside = !inside && withOutsideLabels;
        const extent = outside ? x1 + labelWidth : x1;
        let row = rowEnds.findIndex((end) => end + 6 < x0);
        if (row < 0) row = rowEnds.length;
        rowEnds[row] = extent;
        return { feature, x0, x1, row, inside, outside };
      });
    return { placed, rows: Math.max(1, rowEnds.length) };
  }

  linearMap() {
    const data = this.data;
    let packed = this.packLinear(true);
    if (packed.rows > MAX_LABEL_ROWS) packed = this.packLinear(false);
    const { placed, rows } = packed;
    const height = LINEAR.top + rows * LINEAR.lane + 12;
    const root = svg("svg", {
      viewBox: `0 0 ${LINEAR.width} ${height}`,
      role: "img",
      "aria-label": `Linear map of ${data.name}`,
    });
    // Two boxes: the view of a looping record can run past its end.
    const markers = [0, 1].map(() =>
      svg("rect", { class: "abi-sv-view", y: 2, height: height - 4, rx: 4 }),
    );
    this.viewMarkers.push({ kind: "linear", nodes: markers });
    root.append(...markers);
    root.appendChild(
      svg("line", {
        x1: LINEAR.margin,
        y1: 32,
        x2: LINEAR.width - LINEAR.margin,
        y2: 32,
        class: "abi-sv-backbone",
      }),
    );
    const step = niceStep(data.length, 9);
    for (let tick = 0; tick <= data.length; tick += step) {
      const x = this.linearX(Math.max(1, tick));
      root.appendChild(
        svg("line", { x1: x, y1: 32, x2: x, y2: 38, class: "abi-sv-tickline" }),
      );
      root.appendChild(
        svg(
          "text",
          { x, y: 22, class: "abi-sv-ticktext", "text-anchor": "middle" },
          fmt(Math.max(1, tick)),
        ),
      );
    }
    for (const { feature, x0, x1, row, inside, outside } of placed) {
      const y = LINEAR.top + row * LINEAR.lane;
      const group = svg("g", {
        class: "abi-sv-mapfeat",
        "data-feature": feature.id,
      });
      group.appendChild(
        svg("title", {}, `${feature.name} (${locationText(feature)})`),
      );
      const parts = [...feature.parts].sort((a, b) => a[0] - b[0]);
      const last = feature.parts[feature.parts.length - 1];
      for (let k = 0; k < parts.length - 1; k += 1) {
        // On a circular record a feature across the origin has a part at each
        // end: no line between them across the whole map.
        if (
          data.topology === "circular" &&
          parts[k + 1][0] - parts[k][1] > data.length / 2
        )
          continue;
        group.appendChild(
          svg("line", {
            x1: this.linearX(parts[k][1] + 1),
            y1: y + 7,
            x2: this.linearX(parts[k + 1][0]),
            y2: y + 7,
            stroke: feature.colour,
            "stroke-width": 1.5,
            opacity: 0.7,
          }),
        );
      }
      for (const part of parts) {
        const a = this.linearX(part[0]);
        const b = Math.max(a + 3, this.linearX(part[1] + 1));
        const head = part === last && b - a > 10 ? 8 : 0;
        let d = `M${a.toFixed(1)},${y} H${b.toFixed(1)} V${y + 14} H${a.toFixed(1)} Z`;
        if (head && feature.strand === 1)
          d = `M${a.toFixed(1)},${y} H${(b - head).toFixed(1)} L${b.toFixed(1)},${y + 7} L${(b - head).toFixed(1)},${y + 14} H${a.toFixed(1)} Z`;
        if (head && feature.strand === -1)
          d = `M${(a + head).toFixed(1)},${y} H${b.toFixed(1)} V${y + 14} H${(a + head).toFixed(1)} L${a.toFixed(1)},${y + 7} Z`;
        group.appendChild(
          svg("path", { d, fill: feature.colour, class: "abi-sv-bar" }),
        );
      }
      const name =
        feature.name.length > 28
          ? `${feature.name.slice(0, 27)}…`
          : feature.name;
      if (inside)
        group.appendChild(
          svg(
            "text",
            {
              x: x0 + 6,
              y: y + 11,
              class: "abi-sv-barlabel",
              fill: feature.textColour,
            },
            name,
          ),
        );
      else if (outside)
        group.appendChild(
          svg("text", { x: x1 + 6, y: y + 11, class: "abi-sv-maplabel" }, name),
        );
      root.appendChild(group);
    }
    return root;
  }

  drawViewMarker() {
    if (!this.viewRange || !this.data) return;
    const [from, to, wrapped] = this.viewRange;
    for (const { kind, nodes } of this.viewMarkers) {
      if (kind === "circular") {
        const [marker] = nodes;
        const a = this.angle(from);
        const b = this.angle(to + 1) + (wrapped ? 2 * Math.PI : 0);
        if (b - a >= 2 * Math.PI - 0.01) {
          marker.setAttribute("d", "");
          continue;
        }
        const inner = 92;
        const outer = CIRCLE.r + 10;
        const [x0, y0] = this.point(inner, a);
        const [x1, y1] = this.point(outer, a);
        const [x2, y2] = this.point(outer, b);
        const [x3, y3] = this.point(inner, b);
        const large = b - a > Math.PI ? 1 : 0;
        marker.setAttribute(
          "d",
          `M${x0.toFixed(1)},${y0.toFixed(1)} L${x1.toFixed(1)},${y1.toFixed(1)} A${outer},${outer} 0 ${large} 1 ${x2.toFixed(1)},${y2.toFixed(1)} L${x3.toFixed(1)},${y3.toFixed(1)} A${inner},${inner} 0 ${large} 0 ${x0.toFixed(1)},${y0.toFixed(1)} Z`,
        );
        continue;
      }
      const spans = wrapped
        ? [
            [from, this.data.length],
            [1, to],
          ]
        : [[from, to]];
      // At Fit the box would cover the lot, and says nothing.
      const whole = !wrapped && from <= 1 && to >= this.shownLength;
      nodes.forEach((marker, index) => {
        const span = whole ? null : spans[index];
        marker.style.display = span ? "" : "none";
        if (!span) return;
        const x0 = this.linearX(span[0]) - 3;
        const x1 = this.linearX(span[1]) + 3;
        marker.setAttribute("x", x0.toFixed(1));
        marker.setAttribute("width", Math.max(6, x1 - x0).toFixed(1));
      });
    }
  }

  // ---- selection and status -------------------------------------------------

  // Pick a feature: its bases are shaded, and copied as its sequence. A
  // picked coding sequence shows its translation.
  selectFeature(id, scroll = true) {
    const feature = this.features.find((item) => item.id === id) || null;
    this.selected = feature;
    this.selRange = null;
    // Shift extends from the feature's ends, except across the origin.
    const spans = feature !== null && !this.crossesOrigin(feature);
    this.edgeAnchor = spans ? feature.start - 1 : null;
    this.edgeFocus = spans ? Math.min(feature.end, this.shownLength) : null;
    this.caretAtLineEnd = false;
    if (feature?.translation && this.translated !== feature) {
      this.translated = feature;
      // Its translation makes lines taller: the feature stays where it was.
      if (prefs.translation)
        this.renderSequence(true, this.capturePlace(this.inViewStart(feature)));
    }
    this.paintSelection();
    this.paintCaret();
    this.markSelection();
    this.updateStatus();
    if (feature && scroll)
      this.scrollToPosition(this.featureScrollStart(feature));
  }

  // Let go of the picked feature. The translation shown stays.
  unpick() {
    if (!this.selected) return;
    this.selected = null;
    this.markSelection();
  }

  // The first position in view that a feature covers, or null.
  inViewStart(feature) {
    if (!this.viewRange) return null;
    const [from, to, wrapped] = this.viewRange;
    if (wrapped) return null;
    const starts = feature.parts
      .filter(([a, b]) => a <= to && b >= from)
      .map(([a]) => Math.max(a, from));
    return starts.length ? Math.min(...starts) : null;
  }

  // Whether a feature of a circular record runs across the origin.
  crossesOrigin(feature) {
    if (this.data?.topology !== "circular") return false;
    const sorted = [...feature.parts].sort((a, b) => a[0] - b[0]);
    return sorted.some(
      (part, k) =>
        k + 1 < sorted.length &&
        sorted[k + 1][0] - part[1] > this.data.length / 2,
    );
  }

  // Where to show a feature from: its start, or for one across the origin of
  // a circular record, the part before the origin (where it begins).
  featureScrollStart(feature) {
    const parts = [...feature.parts].sort((a, b) => a[0] - b[0]);
    if (this.data?.topology === "circular")
      for (let k = 0; k + 1 < parts.length; k += 1)
        if (parts[k + 1][0] - parts[k][1] > this.data.length / 2)
          return parts[k + 1][0];
    return feature.start;
  }

  markSelection() {
    const id = this.selected ? String(this.selected.id) : null;
    for (const node of [
      ...this.root.querySelectorAll(".abi-sv-mapfeat, .abi-sv-table tbody tr"),
      ...this.modalMap.querySelectorAll(".abi-sv-mapfeat"),
    ]) {
      node.classList.toggle(
        "abi-sv-selected",
        id !== null && node.dataset.feature === id,
      );
    }
    for (const bar of this.seqEl.querySelectorAll(".abi-sv-feat"))
      bar.classList.toggle(
        "abi-sv-feat-selected",
        id !== null && bar.dataset.feature === id,
      );
    const row = this.tableBody.querySelector(".abi-sv-selected");
    if (row) row.scrollIntoView({ block: "nearest" });
  }

  updateStatus() {
    const data = this.data;
    if (!data) return;
    const feature = this.selected;
    this.detailEl.replaceChildren();
    this.noteEl.replaceChildren();
    if (feature) {
      const swatch = el("span", "abi-sv-swatch");
      swatch.style.background = feature.colour;
      const parts = [
        feature.name,
        feature.type.replaceAll("_", " "),
        locationText(feature),
        `${fmt(feature.length)} bp`,
        directionText(feature.strand),
      ];
      if (feature.translation)
        parts.push(`${fmt(feature.translation.amino_acids)} aa`);
      if (feature.note) parts.push(feature.note);
      this.detailEl.append(swatch, parts.join(" · "));
      if (feature.translation?.note) {
        const tone = { ok: "ok", warning: "warning", info: "info" }[
          feature.translation.tone
        ];
        this.noteEl.appendChild(
          el(
            "span",
            `abi-tv-badge abi-tv-badge-${tone}`,
            feature.translation.note,
          ),
        );
      }
    } else if (this.editingBases()) {
      const note = data.bases.note;
      this.detailEl.textContent = note
        ? note.label
        : "Editing bases: click where to type, or drag over bases to replace them";
      for (const text of note?.effects || [])
        this.noteEl.appendChild(
          el(
            "span",
            `abi-tv-badge abi-tv-badge-${note.warning ? "warning" : "info"}`,
            text,
          ),
        );
    } else {
      const summary = [`${fmt(data.length)} bp`, data.topology];
      if (this.looping) summary.push("scrolls round past the origin");
      if (data.orientation === "reverse_complement")
        summary.push("shown reverse-complemented");
      if (this.features.length && this.edgeFocus === null)
        summary.push("click a feature to see its details and translation");
      this.detailEl.textContent = summary.join(" · ");
      if (data.unsaved)
        this.noteEl.appendChild(
          el("span", "abi-tv-badge abi-tv-badge-warning", data.unsaved),
        );
    }
    if (this.said)
      this.noteEl.replaceChildren(
        el("span", "abi-tv-badge abi-tv-badge-warning abi-sv-said", this.said),
      );
    const bases = data.bases;
    this.markBtn.hidden = !(
      this.editingBases() &&
      !feature &&
      bases.note?.marks
    );
    this.basesBtn.hidden = !(this.editable && bases);
    this.basesBtn.textContent = bases?.editing
      ? "✓ Done editing"
      : "Edit bases";
    this.basesBtn.setAttribute("aria-pressed", String(Boolean(bases?.editing)));
    this.basesBtn.disabled = Boolean(bases?.locked_because);
    this.basesBtn.title =
      bases?.locked_because ||
      (bases?.editing
        ? "Lock the bases again"
        : "Unlock the bases, to type, delete and paste in the sequence");
    this.copyDnaBtn.hidden = !feature;
    this.copyProteinBtn.hidden = !feature?.translation;
    const hit = this.selRange || feature ? null : this.hits[this.hitIndex];
    this.addBtn.hidden = !(this.editable && (this.selRange || hit));
    this.editBtn.hidden = !(this.editable && feature);
    this.deleteBtn.hidden = !(this.editable && feature);
    this.selEl.textContent = this.selRange
      ? this.selRange[0] === this.selRange[1]
        ? `Base ${fmt(this.selRange[0])} · ${data.sequence[this.selRange[0] - 1]}`
        : `Selected ${fmt(this.selRange[0])}–${fmt(this.selRange[1])} · ${fmt(this.selRange[1] - this.selRange[0] + 1)} bp`
      : feature
        ? ""
        : hit
          ? `Match ${fmt(hit[0])}–${fmt(hit[1])} · ${directionArrow(hit[2])} ${matchStrandText(hit[2])}`
          : this.caretText();
    this.copyBtn.title = this.selRange
      ? "Copy the selected bases (Ctrl/Cmd + C), or as FASTA"
      : feature
        ? `Copy ${feature.name} (Ctrl/Cmd + C), or the whole sequence`
        : "Copy the sequence, or as FASTA";
    const tools = data.tools || {};
    this.saveBtn.hidden = !(
      data.unsaved &&
      tools.genbank &&
      !(feature && this.editingBases())
    );
    this.drops.tools.el.hidden = !(
      this.editable &&
      (tools.add || tools.orfs || tools.genbank)
    );
    this.undoBtn.hidden = !tools.undo_label;
    this.undoBtn.title = tools.undo_label ? `${tools.undo_label} (Ctrl+Z)` : "";
    this.redoBtn.hidden = !tools.redo_label;
    this.redoBtn.title = tools.redo_label
      ? `${tools.redo_label} (Ctrl+Shift+Z)`
      : "";
  }

  // Where the caret is, by the bases on either side of it.
  caretText() {
    const edge = this.edgeFocus;
    if (edge === null) return "";
    if (edge === 0) return "Caret before base 1";
    if (edge === this.shownLength) return `Caret after base ${fmt(edge)}`;
    return `Caret between ${fmt(edge)} and ${fmt(edge + 1)}`;
  }

  // ---- selecting bases -------------------------------------------------------

  // The base nearest a point in the pane, the edge between bases nearest it
  // (and whether that is the line's end), and which copy of the lines it is
  // in (-1, 0 or 1 with the circular loop, else 0). Every row of a line
  // counts (ruler, bases, other strand, translation, features), and so do the
  // line numbers and the space beside the bases: left of the bases is the
  // line's first base, right of them its last. Above the first line is base
  // 1; below the last line, the last base.
  pointAt(clientX, clientY) {
    const tops = this.lineTops;
    if (!this.lap || !tops.length || !this.perLine) return null;
    const box = this.seqEl.getBoundingClientRect();
    let y = clientY - box.top - this.seqEl.clientTop + this.seqEl.scrollTop;
    let lap = 0;
    if (this.looping && this.lapHeight > 0) {
      lap = clamp(Math.floor((y - this.lapTop) / this.lapHeight), -1, 1);
      y -= lap * this.lapHeight;
    }
    if (y < tops[0]) return { position: 1, edge: 0, atLineEnd: false, lap };
    let lo = 0;
    let hi = tops.length - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (tops[mid] <= y) lo = mid;
      else hi = mid - 1;
    }
    const laps = this.seqEl.querySelectorAll(":scope > .abi-sv-lap");
    const lapEl = (this.looping ? laps[lap + 1] : null) || this.lap;
    const row = lapEl.children[lo];
    if (lo === tops.length - 1 && row && y >= tops[lo] + row.offsetHeight)
      return {
        position: this.shownLength,
        edge: this.shownLength,
        atLineEnd: true,
        lap,
      };
    const start = lo * this.perLine + 1;
    const end = Math.min(this.shownLength, start + this.perLine - 1);
    const bases = row?.querySelector(".abi-sv-bases");
    const left = bases ? bases.getBoundingClientRect().left : box.left;
    const column = (clientX - left) / (this.charW || 8);
    const edge = clamp(start - 1 + Math.round(column), start - 1, end);
    return {
      position: clamp(start + Math.floor(column), start, end),
      edge,
      atLineEnd: edge === end,
      lap,
    };
  }

  // Select bases from anchor to focus (1-based, either order). With anchor
  // null, nothing is selected: the caret stays at the moving end.
  setSelection(anchor, focus = anchor) {
    if (anchor === null) {
      if (this.edgeFocus !== null) this.setEdges(this.edgeFocus);
      return;
    }
    if (anchor <= focus) this.setEdges(anchor - 1, focus);
    else this.setEdges(anchor, focus - 1);
  }

  // Select the bases between two edges, or put the caret at one. Either lets
  // go of a picked feature.
  setEdges(anchor, focus = anchor, atLineEnd = false) {
    if (
      !this.selected &&
      anchor === this.edgeAnchor &&
      focus === this.edgeFocus &&
      atLineEnd === this.caretAtLineEnd
    )
      return;
    this.unpick();
    this.edgeAnchor = anchor;
    this.edgeFocus = focus;
    this.caretAtLineEnd = atLineEnd;
    this.selRange = this.rangeBetweenEdges();
    this.paintSelection();
    this.paintCaret();
    this.updateStatus();
  }

  rangeBetweenEdges() {
    const { edgeAnchor: a, edgeFocus: b } = this;
    if (a === null || b === null || a === b) return null;
    return [Math.min(a, b) + 1, Math.max(a, b)];
  }

  // The line an edge is shown on.
  lineOfEdge(edge, atLineEnd = this.caretAtLineEnd) {
    const ends =
      edge > 0 &&
      edge % this.perLine === 0 &&
      (atLineEnd || edge === this.shownLength);
    return Math.floor(edge / this.perLine) - (ends ? 1 : 0);
  }

  revealEdge(edge) {
    this.revealPosition(this.lineOfEdge(edge) * this.perLine + 1);
  }

  // The caret, in every copy of the lines. Selected bases or a picked feature
  // take its place.
  paintCaret() {
    for (const node of this.seqEl.querySelectorAll(".abi-sv-caret"))
      node.remove();
    const edge = this.edgeFocus;
    if (edge === null || this.selRange || this.selected || !this.perLine)
      return;
    const line = this.lineOfEdge(edge);
    const rows = prefs.bothStrands ? 2 : 1;
    for (const lapEl of this.seqEl.querySelectorAll(":scope > .abi-sv-lap")) {
      const row = lapEl.children[line];
      if (!row?.classList.contains("abi-sv-line")) continue;
      const caret = el("span", "abi-sv-caret");
      caret.style.cssText = `top:${ROW.ruler}px;left:calc(var(--abi-sv-ch) * ${edge - line * this.perLine});height:${ROW.bases * rows + 4}px`;
      row.lastElementChild.appendChild(caret);
    }
  }

  // Move the caret, or with extend the selection's moving end, by a key.
  // Returns whether the key was one that moves it.
  moveCaret(event) {
    const { key, shiftKey: extend } = event;
    const command = IS_MAC && event.metaKey && !event.altKey;
    const jump = IS_MAC
      ? event.altKey && !event.metaKey
      : event.ctrlKey && !event.altKey;
    if ((event.ctrlKey || event.metaKey || event.altKey) && !command && !jump)
      return false;
    const last = this.shownLength;
    const perLine = this.perLine;
    const placed = this.edgeFocus !== null;
    // Nowhere yet: start from the first base in view.
    const from = placed ? this.edgeFocus : (this.viewRange?.[0] ?? 1) - 1;
    const line = this.lineOfEdge(from);
    const spanned = placed && (this.selRange || this.selected);
    const ends = spanned
      ? [
          Math.min(this.edgeAnchor, this.edgeFocus),
          Math.max(this.edgeAnchor, this.edgeFocus),
        ]
      : null;
    const page = Math.max(
      1,
      Math.floor(
        (this.seqEl.clientHeight * this.lineTops.length) /
          Math.max(1, this.lap?.offsetHeight ?? 1),
      ) - 1,
    );
    const step = jump ? 10 : 1;
    let to;
    let atLineEnd = false;
    const lineStart = line * perLine;
    const lineEnd = Math.min(last, (line + 1) * perLine);
    if (key === "ArrowLeft" || key === "ArrowRight") {
      const right = key === "ArrowRight";
      if (command) {
        to = right ? lineEnd : lineStart;
        atLineEnd = right;
      } else if (ends && !extend && !jump) to = ends[right ? 1 : 0];
      else to = from + (right ? step : -step);
    } else if (key === "ArrowUp" || key === "ArrowDown") {
      const down = key === "ArrowDown";
      if (command) to = down ? last : 0;
      else {
        to = from + (down ? step : -step) * perLine;
        atLineEnd = this.caretAtLineEnd;
      }
    } else if (key === "PageUp" || key === "PageDown") {
      if (jump) return false;
      to = from + (key === "PageDown" ? page : -page) * perLine;
      atLineEnd = this.caretAtLineEnd;
    } else if (key === "Home") to = jump || command ? 0 : lineStart;
    else if (key === "End") {
      to = jump || command ? last : lineEnd;
      atLineEnd = true;
    } else return false;
    to = clamp(to, 0, last);
    this.setEdges(extend ? (this.edgeAnchor ?? from) : to, to, atLineEnd);
    this.revealEdge(to);
    return true;
  }

  // Redraw the selection marks on the lines it covers now or covered before,
  // in every copy of the lines.
  paintSelection() {
    const perLine = this.perLine;
    if (!perLine || !this.lap) return;
    // Selected bases, or else those of the picked feature.
    const ranges = this.shadedRanges();
    const was = this.paintedSel;
    const now = ranges.length
      ? [
          Math.floor((Math.min(...ranges.map(([a]) => a)) - 1) / perLine),
          Math.floor((Math.max(...ranges.map(([, b]) => b)) - 1) / perLine),
        ]
      : null;
    this.paintedSel = now;
    const lo = Math.min(was ? was[0] : Infinity, now ? now[0] : Infinity);
    const hi = Math.max(was ? was[1] : -Infinity, now ? now[1] : -Infinity);
    if (lo > hi) return;
    for (const lapEl of this.seqEl.querySelectorAll(":scope > .abi-sv-lap"))
      for (let line = lo; line <= hi; line += 1) {
        const row = lapEl.children[line];
        if (row?.classList.contains("abi-sv-line"))
          this.paintLineSelection(row, line, ranges);
      }
  }

  shadedRanges() {
    if (this.selRange) return [this.selRange];
    if (!this.selected) return [];
    return this.selected.parts
      .filter(([a]) => a <= this.shownLength)
      .map(([a, b]) => [a, Math.min(b, this.shownLength)]);
  }

  paintLineSelection(row, line, ranges) {
    const body = row.lastElementChild;
    if (!body) return;
    const start = line * this.perLine + 1;
    const end = Math.min(this.shownLength, start + this.perLine - 1);
    for (const mark of body.querySelectorAll(":scope > .abi-sv-sel"))
      mark.remove();
    const rows = prefs.bothStrands ? 2 : 1;
    for (const range of ranges) {
      const from = Math.max(range[0], start);
      const to = Math.min(range[1], end);
      if (from > to) continue;
      const mark = el("span", "abi-sv-sel");
      mark.style.cssText = `top:${ROW.ruler + 2}px;left:calc(var(--abi-sv-ch) * ${from - start});width:calc(var(--abi-sv-ch) * ${to - from + 1});height:${ROW.bases * rows}px`;
      mark.classList.toggle("abi-sv-sel-soft", !this.selRange);
      mark.classList.toggle("abi-sv-sel-first", from === range[0]);
      mark.classList.toggle("abi-sv-sel-last", to === range[1]);
      // One base would be a faint letter: it gets an outline.
      mark.classList.toggle("abi-sv-sel-one", range[0] === range[1]);
      body.insertBefore(mark, body.querySelector(":scope > .abi-sv-bases"));
    }
  }

  // The drag's moving end, from the pointer. The pointer counts as inside
  // the pane (the pane scrolls on, see autoScroll), and the selection stops
  // at the origin rather than running on into another copy of the lines.
  dragTo(clientX, clientY) {
    const drag = this.selDrag;
    if (!drag) return;
    const box = this.seqEl.getBoundingClientRect();
    const top = box.top + this.seqEl.clientTop;
    const y = clamp(clientY, top + 1, top + this.seqEl.clientHeight - 1);
    const point = this.pointAt(clientX, y);
    if (!point) return;
    let focus = point.edge;
    if (point.lap < drag.lap) focus = 0;
    else if (point.lap > drag.lap) focus = this.shownLength;
    this.setEdges(drag.anchor, focus, point.atLineEnd);
  }

  // While a drag is at or past the pane's top or bottom edge, scroll it,
  // faster further out.
  autoScroll() {
    if (this.scrollFrame) return;
    const step = () => {
      this.scrollFrame = 0;
      const drag = this.selDrag;
      if (!drag || !drag.moved) return;
      const box = this.seqEl.getBoundingClientRect();
      let dy = 0;
      if (drag.y < box.top + AUTOSCROLL_EDGE)
        dy = -Math.min(36, 1 + (box.top + AUTOSCROLL_EDGE - drag.y) / 4);
      else if (drag.y > box.bottom - AUTOSCROLL_EDGE)
        dy = Math.min(36, 1 + (drag.y - box.bottom + AUTOSCROLL_EDGE) / 4);
      if (!dy) return;
      const before = this.seqEl.scrollTop;
      this.seqEl.scrollTop = before + dy;
      if (this.seqEl.scrollTop === before) return;
      this.dragTo(drag.x, drag.y);
      this.scrollFrame = requestAnimationFrame(step);
    };
    this.scrollFrame = requestAnimationFrame(step);
  }

  // Scroll just enough to show a base's line.
  revealPosition(position) {
    const line = Math.floor((position - 1) / this.perLine);
    let top = this.lineTops[line];
    if (top === undefined) return;
    const height = this.lap?.children[line]?.offsetHeight ?? 0;
    const view = this.seqEl.scrollTop;
    if (this.looping)
      top = [top - this.lapHeight, top, top + this.lapHeight].reduce(
        (best, option) =>
          Math.abs(option - view) < Math.abs(best - view) ? option : best,
      );
    if (top < view) this.seqEl.scrollTop = top - 8;
    else if (top + height > view + this.seqEl.clientHeight)
      this.seqEl.scrollTop = top + height - this.seqEl.clientHeight + 8;
  }

  // A press on the pane's own scroll bars, not its lines.
  onScrollbar(event) {
    const box = this.seqEl.getBoundingClientRect();
    return (
      event.clientX - box.left - this.seqEl.clientLeft >=
        this.seqEl.clientWidth ||
      event.clientY - box.top - this.seqEl.clientTop >= this.seqEl.clientHeight
    );
  }

  selectedBases(reverse = false) {
    if (!this.selRange || !this.data) return "";
    const bases = this.data.sequence.slice(
      this.selRange[0] - 1,
      this.selRange[1],
    );
    return reverse ? reverseComplement(bases) : bases;
  }

  // What Copy takes: the selected bases, or the picked feature's sequence (in
  // its own direction, its parts joined). Null with neither.
  copyTarget() {
    if (this.selRange) return this.selectedBases();
    return this.selected ? this.featureDna(this.selected) : null;
  }

  // ---- find ---------------------------------------------------------------

  // current: the match to stay on, when the same search runs again.
  runFind(current = -1) {
    if (!this.data) return;
    const query = this.findInput.value.trim();
    // A position or a range: Enter goes there (see goTo).
    this.goTarget = parseGoTo(query);
    if (this.goTarget || partialGoTo(query)) {
      const searching = this.hits.length > 0 || this.featureHits.length > 0;
      this.featureHits = [];
      this.hits = [];
      this.hitIndex = -1;
      this.featureHitIndex = -1;
      this.findCount.textContent = this.goTarget
        ? this.goToText(this.goTarget)
        : "Type where the range ends";
      // Redraw only to take away the marks of an earlier search.
      if (searching) this.renderSequence(true);
      this.updateStatus();
      return;
    }
    // A query that is part of a feature name finds features; otherwise bases.
    this.featureHits =
      query.length >= 2
        ? this.features.filter((feature) =>
            feature.name.toLowerCase().includes(query.toLowerCase()),
          )
        : [];
    this.hits = this.featureHits.length
      ? []
      : findMatches(this.data.sequence.slice(0, this.shownLength), query);
    this.hitIndex = this.hits[current] ? current : -1;
    this.featureHitIndex = -1;
    if (!query) this.findCount.textContent = "";
    else if (this.hitIndex >= 0)
      this.findCount.textContent = `${this.hitIndex + 1} of ${fmt(this.hits.length)} · both strands`;
    else if (this.hits.length)
      this.findCount.textContent = `${fmt(this.hits.length)} match${this.hits.length === 1 ? "" : "es"} · both strands`;
    else if (this.featureHits.length)
      this.findCount.textContent = `${this.featureHits.length} feature${this.featureHits.length === 1 ? "" : "s"}`;
    else this.findCount.textContent = query.length < 2 ? "" : "No matches";
    this.renderSequence(true);
    this.updateStatus();
  }

  // What Enter would do with a position or range, or why it can't.
  goToText([first, last]) {
    const length = this.shownLength;
    const lo = Math.min(first, last);
    const hi = Math.max(first, last);
    if (lo < 1) return "Positions start at 1";
    if (hi > length) return `Past the end · ${fmt(length)} bp`;
    if (first > last && this.data.topology === "circular")
      return "Across the origin: select each side";
    return lo === hi
      ? `Enter: go to ${fmt(lo)}`
      : `Enter: select ${fmt(lo)}–${fmt(hi)}`;
  }

  // Select a position, or positions first–last, and scroll to it.
  goTo([first, last]) {
    const lo = Math.min(first, last);
    const hi = Math.max(first, last);
    if (lo < 1 || hi > this.shownLength) return false;
    if (first > last && this.data.topology === "circular") return false;
    this.setSelection(lo, hi);
    this.scrollToPosition(lo);
    this.findCount.textContent =
      lo === hi ? `At ${fmt(lo)}` : `Selected ${fmt(lo)}–${fmt(hi)}`;
    return true;
  }

  stepFind(direction) {
    if (this.hits.length) {
      const count = this.hits.length;
      if (this.hitIndex < 0) {
        const from = this.viewRange ? this.viewRange[0] : 1;
        const next = this.hits.findIndex(([a]) => a >= from);
        this.hitIndex = direction > 0 ? Math.max(next, 0) : count - 1;
      } else {
        this.hitIndex = (this.hitIndex + direction + count) % count;
      }
      this.findCount.textContent = `${this.hitIndex + 1} of ${fmt(count)} · both strands`;
      this.renderSequence(true);
      this.updateStatus();
      this.scrollToPosition(this.hits[this.hitIndex][0]);
    } else if (this.featureHits.length) {
      const count = this.featureHits.length;
      this.featureHitIndex = (this.featureHitIndex + direction + count) % count;
      const feature = this.featureHits[this.featureHitIndex];
      this.selectFeature(feature.id);
      this.findCount.textContent = `${this.featureHitIndex + 1} of ${count} feature${count === 1 ? "" : "s"}`;
    }
  }

  // ---- editing ------------------------------------------------------------

  sendEdit(request) {
    if (!this.editable || !this.setTrigger) return;
    this.whenSaved(() =>
      this.setTrigger?.("edit_feature", { ...request, nonce: Date.now() }),
    );
  }

  // ---- editing bases --------------------------------------------------------

  editingBases() {
    return Boolean(this.editable && this.data?.bases?.editing);
  }

  toggleEditing() {
    this.sendEdit({ action: this.editingBases() ? "lock" : "unlock" });
    this.seqEl.focus({ preventScroll: true });
  }

  // Just unlocked: a caret, never a selection, so that the first letter typed
  // can't replace a whole feature.
  beginEditing() {
    this.said = null;
    const edge =
      this.edgeFocus === null
        ? (this.viewRange?.[0] ?? 1) - 1
        : Math.min(this.edgeAnchor ?? this.edgeFocus, this.edgeFocus);
    this.setEdges(clamp(edge, 0, this.shownLength));
    this.updateStatus();
    // The dialog that asked takes the focus with it as it goes.
    for (const wait of [0, 300, 700])
      setTimeout(() => {
        const at = document.activeElement;
        if (!at || at === document.body || at.closest?.(".abi-sv-toolbar"))
          this.seqEl.focus({ preventScroll: true });
      }, wait);
  }

  // A line in the status bar for a few seconds: why a key did nothing.
  say(text) {
    this.said = text;
    clearTimeout(this.sayTimer);
    this.sayTimer = setTimeout(() => {
      this.said = null;
      this.updateStatus();
    }, SAY_MS);
    this.updateStatus();
  }

  sayLocked() {
    this.say(
      this.data.bases?.locked_because ||
        "The bases are locked: press Edit bases to change them",
    );
  }

  // Letters at the caret or over the selected bases.
  typeBases(text) {
    if (this.holding !== null) {
      this.waiting.push(() => this.typeBases(text));
      return;
    }
    if (this.selected) {
      this.say(
        `${this.selected.name} is picked, not its bases: click where to type, or drag over the bases to replace`,
      );
      return;
    }
    if (this.edgeFocus === null) {
      this.say("Click where to type first");
      return;
    }
    const [start, end] = this.selRange
      ? [this.selRange[0] - 1, this.selRange[1]]
      : [this.edgeFocus, this.edgeFocus];
    this.editBases(start, end, text.toUpperCase().replaceAll("U", "T"));
  }

  // Backspace and Delete.
  deleteBases(back) {
    if (this.holding !== null) {
      this.waiting.push(() => this.deleteBases(back));
      return;
    }
    if (this.selRange) {
      this.editBases(this.selRange[0] - 1, this.selRange[1], "");
      return;
    }
    const edge = this.edgeFocus;
    if (edge === null) this.say("Click where to delete first");
    else if (back && edge > 0) this.editBases(edge - 1, edge, "");
    else if (!back && edge < this.shownLength)
      this.editBases(edge, edge + 1, "");
  }

  // Make one edit: drawn now, sent to the page in a moment.
  editBases(start, end, text, { group = null } = {}) {
    const data = this.data;
    const length = data.length - (end - start) + text.length;
    if (length < 1) {
      this.say("A sequence needs at least one base");
      return;
    }
    if (length > data.bases.limit) {
      this.say(`That would be over ${fmt(data.bases.limit)} bp`);
      return;
    }
    const kind = text ? "type" : "delete";
    // The run goes on if the caret is where it was left.
    const goesOn =
      !this.selRange &&
      this.run.kind === kind &&
      this.run.edge === this.edgeFocus;
    if (group === null && !goesOn) this.run.group += 1;
    this.lastSeq += 1;
    const edit = {
      seq: this.lastSeq,
      group: group ?? this.run.group,
      start,
      end,
      text,
      length: data.length,
    };
    this.pending.push(edit);
    this.said = null;
    this.data = withEdit(data, edit);
    const caret = start + text.length;
    this.run = { group: this.run.group, kind, edge: caret };
    this.selected = null;
    this.edgeAnchor = this.edgeFocus = caret;
    this.caretAtLineEnd = false;
    this.selRange = null;
    // The page's answer draws it all afresh.
    this.signature = null;
    if (!this.editFrame)
      this.editFrame = requestAnimationFrame(() => this.drawEdits());
    if (this.sentSeq <= this.ackSeq) this.sendSoon(SEND_AFTER);
  }

  // The lines after edits not answered yet. The map, the table and the search
  // follow with the page's answer.
  drawEdits() {
    this.editFrame = 0;
    const hold = this.capturePlace();
    const translatedId = this.translated?.id;
    this.takeFeatures();
    this.translated =
      this.features.find(
        (feature) => feature.was === translatedId && feature.translation,
      ) || null;
    for (const feature of [...this.features, ...this.data.features])
      delete feature.was;
    this.hits = [];
    this.paintedSel = null;
    this.renderSequence(true, hold);
    if (this.edgeFocus !== null) this.revealEdge(this.edgeFocus);
    this.updateStatus();
  }

  sendSoon(wait) {
    clearTimeout(this.sendTimer);
    this.sendTimer = setTimeout(() => this.sendPending(), wait);
  }

  // Every edit not answered yet, again if need be: the page skips those it
  // has made.
  sendPending() {
    clearTimeout(this.sendTimer);
    if (!this.pending.length || !this.setTrigger || !this.data) return;
    this.sentSeq = this.lastSeq;
    this.setTrigger("edit_bases", {
      record: this.data.record,
      client: this.client,
      edits: this.pending,
      nonce: Date.now(),
    });
    this.sendSoon(RESEND_AFTER);
  }

  // The page's payload with the edits it hasn't made yet on top.
  takeAnswer(payload) {
    if (this.pending.length) {
      const ack = payload.bases?.ack;
      if (payload.record !== this.data?.record || !payload.bases?.editing)
        this.pending = [];
      else if (ack?.client === this.client) {
        this.ackSeq = Math.max(this.ackSeq, ack.seq);
        this.pending = this.pending.filter(({ seq }) => seq > this.ackSeq);
      }
      if (!this.pending.length) {
        clearTimeout(this.sendTimer);
        this.ackSeq = this.lastSeq;
      }
    }
    if (this.editFrame) {
      cancelAnimationFrame(this.editFrame);
      this.drawEdits();
    }
    return this.pending.reduce(withEdit, payload);
  }

  answerKey(data) {
    return `${data?.record}\u0000${data?.sequence_key}\u0000${data?.features_key}`;
  }

  afterAnswer(data) {
    if (this.holding !== null && this.answerKey(data) !== this.holding)
      this.release();
    if (this.pending.length) {
      if (this.sentSeq <= this.ackSeq) this.sendPending();
    } else this.runWaiting();
  }

  release() {
    clearTimeout(this.holdTimer);
    this.holding = null;
    if (!this.pending.length) this.runWaiting();
  }

  // After the page has made every edit: for what works on its copy of the
  // sequence (undo, features, downloads).
  whenSaved(action) {
    if (!this.pending.length && this.holding === null && !this.waiting.length) {
      action();
      return;
    }
    this.waiting.push(action);
    if (this.pending.length) this.sendPending();
  }

  runWaiting() {
    if (!this.waiting.length || this.settling) return;
    // Once the page has drawn its buttons for this answer.
    this.settling = setTimeout(() => {
      this.settling = 0;
      while (
        this.waiting.length &&
        !this.pending.length &&
        this.holding === null
      )
        this.waiting.shift()();
      // Keys that waited are edits again: what is left waits for them.
    }, 30);
  }

  // Delete with a feature picked while the bases are unlocked: which is meant?
  askWhatToDelete(feature) {
    const parts = [...feature.parts].sort((a, b) => b[0] - a[0]);
    const others = this.features.filter(
      (item) =>
        item.id !== feature.id &&
        item.parts.some(([a, b]) => parts.some(([c, d]) => a <= d && b >= c)),
    );
    const whole = others.filter((item) =>
      item.parts.every(([a, b]) => parts.some(([c, d]) => a >= c && b <= d)),
    );
    const partly = others.filter((item) => !whole.includes(item));
    const names = (items) =>
      items.length > 3
        ? `${items.length} features`
        : items.map((item) => item.name).join(", ");
    const effects = [];
    if (whole.length) effects.push(`also deletes ${names(whole)}`);
    if (partly.length) effects.push(`cuts into ${names(partly)}`);
    const head = el("div", "abi-tv-menu-head");
    head.append(
      el("div", "abi-sv-menu-title", `Delete ${feature.name}?`),
      el(
        "div",
        "abi-sv-menu-sub",
        `${feature.type.replaceAll("_", " ")} · ${locationText(feature)}`,
      ),
    );
    const bar = this.seqEl.querySelector(
      `.abi-sv-lap:not(.abi-sv-lap-copy) .abi-sv-feat[data-feature="${feature.id}"]`,
    );
    const pane = this.seqEl.getBoundingClientRect();
    const box = bar?.getBoundingClientRect();
    const seen = box && box.top >= pane.top && box.bottom <= pane.bottom;
    this.showMenu(
      head,
      [
        this.menuItem("Feature only", "its bases stay · Enter", () => {
          this.deleteFeatures([feature.id]);
          this.seqEl.focus({ preventScroll: true });
        }),
        this.menuItem(
          `Feature and ${fmt(feature.length)} bases`,
          effects.join(", ") || "what follows moves up",
          () => {
            this.run.group += 1;
            const { group } = this.run;
            for (const [a, b] of parts) this.editBases(a - 1, b, "", { group });
            this.run.edge = null;
            this.seqEl.focus({ preventScroll: true });
          },
          "abi-sv-danger",
        ),
      ],
      seen ? box.left + 12 : pane.left + 24,
      seen ? box.bottom : pane.top + 24,
    );
  }

  editPicked() {
    if (this.selected) this.sendEdit({ action: "edit", id: this.selected.id });
  }

  // Ids are places in the list, so nothing stays picked until the page
  // answers: a second Delete would take the next feature.
  deleteFeatures(ids) {
    if (!this.editable) return;
    this.sendEdit(
      ids.length === 1
        ? { action: "delete", id: ids[0] }
        : { action: "delete", ids },
    );
    if (this.selected && ids.includes(this.selected.id)) {
      if (this.edgeFocus !== null) this.setEdges(this.edgeFocus);
      else {
        this.unpick();
        this.paintSelection();
        this.updateStatus();
      }
    }
  }

  requestAdd() {
    if (!this.selRange) {
      if (this.hits[this.hitIndex]) this.requestAddMatch(this.hitIndex);
      return;
    }
    const [start, end] = this.selRange;
    this.sendEdit({ action: "add", start, end });
  }

  // A feature at one match, on the strand it was found on.
  requestAddMatch(index) {
    const [start, end, strand] = this.hits[index];
    this.sendEdit({
      action: "add",
      start,
      end,
      direction: DIRECTION_OF[strand],
    });
  }

  // The base under a point on a sequence line (or its other strand), or null.
  positionAt(target, clientX, clientY) {
    const bases = target
      .closest?.(".abi-sv-line")
      ?.querySelector(".abi-sv-bases");
    if (!bases) return null;
    const box = bases.getBoundingClientRect();
    const length = bases.textContent.length;
    const bottom = box.bottom + (prefs.bothStrands ? box.height : 0);
    if (!length || clientY < box.top || clientY > bottom) return null;
    if (clientX < box.left || clientX >= box.right) return null;
    return (
      Number(bases.dataset.start) +
      Math.floor(((clientX - box.left) / box.width) * length)
    );
  }

  // The match at a position (the current one first), or null.
  hitAt(position) {
    if (position === null) return null;
    const covers = ([a, b]) => a <= position && position <= b;
    if (this.hits[this.hitIndex] && covers(this.hits[this.hitIndex]))
      return this.hitIndex;
    const index = this.hits.findIndex(covers);
    return index < 0 ? null : index;
  }

  // The menu at a point in the page: a feature's, a search match's, the
  // selected bases', or else that of the base under the pointer (position)
  // or of the whole record. Without editing it keeps the copy and select
  // items. hint adds a last line about Shift + right-click.
  openMenu(
    clientX,
    clientY,
    {
      feature = null,
      hit: hitIndex = null,
      position = null,
      hint = false,
    } = {},
  ) {
    if (this.mode !== "viewer" || !this.data) return false;
    const data = this.data;
    const items = [];
    const head = el("div", "abi-tv-menu-head");
    const add = (...item) => items.push(this.menuItem(...item));
    const rule = () => items.push(el("div", "abi-tv-menu-rule"));
    if (feature) {
      head.append(
        el("div", "abi-sv-menu-title", feature.name),
        el(
          "div",
          "abi-sv-menu-sub",
          `${feature.type.replaceAll("_", " ")} · ${locationText(feature)} · ${directionText(feature.strand)}`,
        ),
      );
      if (this.editable)
        add("Edit…", "name, type, direction, location", () =>
          this.sendEdit({ action: "edit", id: feature.id }),
        );
      // Its bases as one selection: a feature in parts selects their whole
      // span; one across the origin of a circular record can't be selected.
      if (!this.crossesOrigin(feature))
        add(
          feature.parts.length > 1 ? "Select its span" : "Select its bases",
          `${fmt(feature.start)}–${fmt(feature.end)}`,
          () => {
            this.setSelection(
              feature.start,
              Math.min(feature.end, this.shownLength),
            );
            this.revealPosition(feature.start);
            this.seqEl.focus({ preventScroll: true });
          },
        );
      add("Copy its sequence", `${fmt(feature.length)} bp`, () =>
        copyText(this.featureDna(feature)),
      );
      if (feature.translation)
        add("Copy protein", `${fmt(feature.translation.amino_acids)} aa`, () =>
          copyText(feature.translation.protein.replace(/\*$/, "")),
        );
      if (this.editable) {
        rule();
        add(
          "Delete",
          "Undo puts it back",
          () => this.deleteFeatures([feature.id]),
          "abi-sv-danger",
        );
      }
    } else if (hitIndex !== null && this.hits[hitIndex]) {
      const [start, end, strand] = this.hits[hitIndex];
      const count = this.hits.length;
      head.append(
        el("div", "abi-sv-menu-title", `Match ${fmt(start)}–${fmt(end)}`),
        el(
          "div",
          "abi-sv-menu-sub",
          `${this.findInput.value.trim().toUpperCase()} · ${matchStrandText(strand)} · ${fmt(hitIndex + 1)} of ${fmt(count)}`,
        ),
      );
      if (this.editable) {
        add(
          "Add feature at this match",
          `${fmt(end - start + 1)} bp · ${directionArrow(strand)}`,
          () => this.requestAddMatch(hitIndex),
        );
        if (count > 1)
          add(
            `Add features at all ${fmt(count)} matches`,
            count > MAX_MATCH_FEATURES
              ? `over ${MAX_MATCH_FEATURES}: narrow the search`
              : "each on its own strand",
            () =>
              this.sendEdit({
                action: "add",
                matches: this.hits.map(([a, b, s]) => [a, b, DIRECTION_OF[s]]),
              }),
            "",
            count > MAX_MATCH_FEATURES,
          );
      }
      add("Select the match", `${fmt(end - start + 1)} bp`, () =>
        this.setSelection(start, end),
      );
      add("Copy match", "5′→3′ as found", () => {
        const bases = data.sequence.slice(start - 1, end);
        copyText(strand === -1 ? reverseComplement(bases) : bases);
      });
    } else if (this.selRange && position === null) {
      const [start, end] = this.selRange;
      head.append(
        el("div", "abi-sv-menu-title", `Selected ${fmt(start)}–${fmt(end)}`),
        el("div", "abi-sv-menu-sub", `${fmt(end - start + 1)} bp`),
      );
      if (this.editingBases())
        add(
          "Delete these bases",
          "Delete",
          () => {
            this.deleteBases(false);
            this.seqEl.focus({ preventScroll: true });
          },
          "abi-sv-danger",
        );
      if (this.editable)
        add("Add feature from selection", "", () => this.requestAdd());
      add("Copy selection", `${fmt(end - start + 1)} bp`, () =>
        copyText(this.selectedBases()),
      );
      add("Copy reverse complement", "5′→3′ on the other strand", () =>
        copyText(this.selectedBases(true)),
      );
      // Features under the selected bases can be deleted from here too.
      const under = this.editable
        ? this.features.filter((item) =>
            item.parts.some(([a, b]) => a <= end && b >= start),
          )
        : [];
      if (under.length) rule();
      for (const item of under.slice(0, MENU_FEATURES))
        add(
          `Delete ${item.name}`,
          `${item.type.replaceAll("_", " ")} · ${locationText(item)}`,
          () => this.deleteFeatures([item.id]),
          "abi-sv-danger",
        );
      if (under.length > 1)
        add(
          `Delete all ${under.length} here`,
          "Undo puts them back",
          () => this.deleteFeatures(under.map((item) => item.id)),
          "abi-sv-danger",
        );
      rule();
      add("Clear selection", "Esc", () => this.setSelection(null));
    } else {
      // A base outside the selection (or with none), or the record.
      if (position !== null) {
        const covering = this.features
          .filter((item) =>
            item.parts.some(([a, b]) => a <= position && position <= b),
          )
          .map((item) => item.name);
        head.append(
          el(
            "div",
            "abi-sv-menu-title",
            `Base ${fmt(position)} · ${data.sequence[position - 1] ?? ""}`,
          ),
          el(
            "div",
            "abi-sv-menu-sub",
            covering.length
              ? `in ${covering.slice(0, 3).join(", ")}${covering.length > 3 ? ` and ${covering.length - 3} more` : ""}`
              : "in no feature",
          ),
        );
      } else {
        head.append(
          el("div", "abi-sv-menu-title", data.name),
          el(
            "div",
            "abi-sv-menu-sub",
            `${fmt(data.length)} bp · ${data.topology}`,
          ),
        );
      }
      if (this.selRange && position !== null) {
        const [a, b] = this.selRange;
        const from = Math.min(a, position);
        const to = Math.max(b, position);
        add(
          "Extend the selection to here",
          `${fmt(from)}–${fmt(to)} · ${fmt(to - from + 1)} bp`,
          () => this.setSelection(position < a ? b : a, position),
        );
      }
      if (this.editable && data.bases && !data.bases.locked_because)
        add(
          this.editingBases() ? "Done editing" : "Edit bases…",
          this.editingBases() ? "lock the bases" : "type, delete, paste",
          () => this.toggleEditing(),
        );
      add("Select all", `${fmt(this.shownLength)} bp`, () => {
        this.setSelection(1, this.shownLength);
        this.seqEl.focus({ preventScroll: true });
      });
      add("Copy sequence", `${fmt(data.length)} bp`, () =>
        copyText(data.sequence),
      );
      add("Copy FASTA", "", () =>
        copyText(`>${data.name}\n${data.sequence}\n`),
      );
    }
    if (hint)
      items.push(
        el(
          "div",
          "abi-tv-menu-hint",
          "Shift + right-click: the browser's menu",
        ),
      );
    this.showMenu(head, items, clientX, clientY);
    return true;
  }

  menuItem(label, note, action, extra = "", disabled = false) {
    const item = el("button", `abi-tv-menu-item ${extra}`.trim());
    item.type = "button";
    item.disabled = disabled;
    item.setAttribute("role", "menuitem");
    item.append(el("span", "", label), el("span", "abi-tv-menu-note", note));
    item.addEventListener("click", () => {
      this.closeMenu();
      action();
    });
    return item;
  }

  showMenu(head, items, clientX, clientY) {
    this.menu.replaceChildren(head, ...items);
    this.menu.hidden = false;
    this.menuOpen = true;
    const rootBox = this.root.getBoundingClientRect();
    const menuBox = this.menu.getBoundingClientRect();
    const left = clamp(
      clientX - rootBox.left + 6,
      4,
      Math.max(4, rootBox.width - menuBox.width - 4),
    );
    let top = clientY - rootBox.top + 6;
    if (top + menuBox.height > rootBox.height - 4)
      top = Math.max(4, clientY - rootBox.top - menuBox.height - 6);
    this.menu.style.left = `${left}px`;
    this.menu.style.top = `${top}px`;
    this.menu
      .querySelector("button:not(:disabled)")
      ?.focus({ preventScroll: true });
  }

  closeMenu() {
    if (!this.menu || this.menu.hidden) return;
    this.menu.hidden = true;
    this.menu.replaceChildren();
    this.menuOpen = false;
  }

  // ---- events -------------------------------------------------------------

  flash(button, text) {
    const original = button.dataset.label || button.textContent;
    button.dataset.label = original;
    button.textContent = text;
    setTimeout(() => {
      if (button.dataset.label) button.textContent = button.dataset.label;
    }, 1300);
  }

  async copy(text, button) {
    if (!text) return;
    this.flash(button, (await copyText(text)) ? "Copied" : "Copy failed");
  }

  bindEvents() {
    const featureClick = (event) => {
      const holder = event.target.closest?.("[data-feature]");
      if (
        !holder ||
        !(this.root.contains(holder) || this.modalEl.contains(holder))
      )
        return false;
      const id = Number(holder.dataset.feature);
      if (this.mode === "features") {
        // The dialog only picks: Python closes it and the viewer selects.
        this.selected =
          this.features.find((feature) => feature.id === id) || null;
        this.markSelection();
        this.setTrigger?.("feature", id);
        return true;
      }
      this.selectFeature(id, !this.seqEl.contains(holder));
      return true;
    };
    // A click on a map off any feature shows that part of the sequence.
    // Returns whether it picked a feature or a position.
    const mapClick = (container, circular) => (event) => {
      if (featureClick(event)) return true;
      if (!this.data) return false;
      const svgEl = container.querySelector("svg");
      if (!svgEl) return false;
      const box = svgEl.getBoundingClientRect();
      const viewBox = svgEl.viewBox.baseVal;
      const x =
        viewBox.x + ((event.clientX - box.left) / box.width) * viewBox.width;
      const y =
        viewBox.y + ((event.clientY - box.top) / box.height) * viewBox.height;
      let fraction;
      if (circular()) {
        const distance = Math.hypot(x - CIRCLE.cx, y - CIRCLE.cy);
        if (distance < 70 || distance > CIRCLE.r + 30) return false;
        const angle = Math.atan2(y - CIRCLE.cy, x - CIRCLE.cx) + Math.PI / 2;
        fraction = ((angle + 2 * Math.PI) % (2 * Math.PI)) / (2 * Math.PI);
      } else {
        fraction = (x - LINEAR.margin) / (LINEAR.width - 2 * LINEAR.margin);
      }
      this.scrollToPosition(
        clamp(Math.round(fraction * this.data.length) + 1, 1, this.shownLength),
      );
      return true;
    };
    this.listen(this.mapEl, "click", (event) => {
      // The end of a drag of the strip is not a click on it.
      if (this.strippedClick) {
        this.strippedClick = false;
        return true;
      }
      return mapClick(this.mapEl, () => this.showsCircularMap())(event);
    });

    // The strip: drag the box to move through the sequence, and its edges to
    // zoom. A press that does not move is left to the click above, so that a
    // tap on a feature still picks it.
    const stripAt = (clientX) => {
      const svgEl = this.stripEl.querySelector("svg");
      if (!svgEl || !this.data) return null;
      const box = svgEl.getBoundingClientRect();
      const units = (clientX - box.left) * (LINEAR.width / box.width);
      const fraction =
        (units - LINEAR.margin) / (LINEAR.width - 2 * LINEAR.margin);
      return clamp(
        Math.round(fraction * this.shownLength) + 1,
        1,
        this.shownLength,
      );
    };
    // STRIP_GRIP pixels of the strip, in bases.
    const grip = () =>
      Math.max(
        1,
        Math.round(
          (STRIP_GRIP / (LINEAR.width - 2 * LINEAR.margin)) * this.shownLength,
        ),
      );
    const edgeAt = (at) => {
      if (at === null || !this.viewRange) return null;
      const [from, to] = this.viewRange;
      if (Math.abs(at - from) <= grip()) return "left";
      if (Math.abs(at - to) <= grip()) return "right";
      return null;
    };
    this.listen(this.stripEl, "pointermove", (event) => {
      if (this.stripDrag) return;
      this.stripEl.style.cursor = edgeAt(stripAt(event.clientX))
        ? "col-resize"
        : "";
    });
    this.listen(this.stripEl, "pointerdown", (event) => {
      this.strippedClick = false;
      if (event.button !== 0 || !this.panes || !this.viewRange) return;
      const at = stripAt(event.clientX);
      if (at === null) return;
      const [from, to] = this.viewRange;
      this.stripDrag = {
        mode: edgeAt(at) ?? "move",
        start: at,
        last: at,
        from,
        to,
        // Pressed away from the box: it comes to the pointer, middle first.
        offset:
          at >= from && at <= to ? at - from : -Math.round((to - from) / 2),
        moved: false,
        pointerId: event.pointerId,
      };
    });
    this.listen(document, "pointermove", (event) => {
      const drag = this.stripDrag;
      if (!drag || event.pointerId !== drag.pointerId) return;
      const at = stripAt(event.clientX);
      if (at === null) return;
      if (!drag.moved && Math.abs(at - drag.start) < grip()) return;
      drag.moved = true;
      drag.last = at;
      event.preventDefault();
      this.stripFrame ||= requestAnimationFrame(() => {
        this.stripFrame = 0;
        this.dragStrip();
      });
    });
    const endStripDrag = (event) => {
      const drag = this.stripDrag;
      if (!drag || (event && event.pointerId !== drag.pointerId)) return;
      this.stripDrag = null;
      cancelAnimationFrame(this.stripFrame);
      this.stripFrame = 0;
      this.strippedClick = drag.moved;
    };
    this.listen(document, "pointerup", endStripDrag);
    this.listen(document, "pointercancel", endStripDrag);
    this.listen(
      this.circEl,
      "click",
      mapClick(this.circEl, () => true),
    );
    // In the popped-out map, a click picks a feature or a position, then the
    // map closes to show it in the sequence.
    const modalClick = mapClick(this.modalMap, () => true);
    this.listen(this.modalMap, "click", (event) => {
      if (modalClick(event)) this.closeModal();
    });
    this.listen(this.popoutBtn, "click", () => this.openModal());
    this.listen(this.modalClose, "click", () => this.closeModal());
    this.listen(this.modalEl, "pointerdown", (event) => {
      // A press on the backdrop, outside the box, closes it.
      if (event.target === this.modalEl) this.closeModal();
    });
    this.listen(document, "keydown", (event) => {
      if (this.modalOpen && event.key === "Escape") {
        event.preventDefault();
        this.closeModal();
      }
    });
    this.listen(this.tableBody, "click", featureClick);
    this.listen(this.tableBody, "keydown", (event) => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        featureClick(event);
      }
    });
    // A click picks a feature; a press that moved selected bases instead.
    this.listen(this.seqEl, "click", (event) => {
      if (!this.suppressClick && !featureClick(event)) {
        // A tap: pressing with a mouse has put the caret there already.
        const point =
          event.pointerType === "touch" && this.mode === "viewer" && this.data
            ? this.pointAt(event.clientX, event.clientY)
            : null;
        if (point) this.setEdges(point.edge, point.edge, point.atLineEnd);
      }
      this.suppressClick = false;
    });
    // A double-click edits a feature, wherever it is drawn, or selects a base.
    const featureDoubleClick = (event) => {
      if (this.mode !== "viewer" || !this.data) return false;
      const holder = event.target.closest?.("[data-feature]");
      if (!holder) return false;
      const id = Number(holder.dataset.feature);
      if (this.selected?.id !== id) this.selectFeature(id, false);
      this.editPicked();
      return true;
    };
    for (const place of [this.mapEl, this.circEl, this.tableBody])
      this.listen(place, "dblclick", featureDoubleClick);
    this.listen(this.seqEl, "dblclick", (event) => {
      if (featureDoubleClick(event) || !this.data || this.mode !== "viewer")
        return;
      if (event.shiftKey || this.onScrollbar(event)) return;
      const point = this.pointAt(event.clientX, event.clientY);
      if (point) this.setSelection(point.position);
    });

    // Selecting bases (see pointAt): press and drag anywhere on the lines.
    // The browser's text selection is off there (user-select in the CSS),
    // which also stops a Mac's right-click from picking a word.
    this.listen(this.seqEl, "pointerdown", (event) => {
      this.suppressClick = false;
      if (this.mode !== "viewer" || !this.data || event.button !== 0) return;
      if (event.pointerType === "touch" || (IS_MAC && event.ctrlKey)) return;
      if (this.onScrollbar(event)) return;
      this.closeMenu();
      const point = this.pointAt(event.clientX, event.clientY);
      if (!point) return;
      const extend = event.shiftKey && this.edgeAnchor !== null;
      const onFeature = Boolean(event.target.closest?.("[data-feature]"));
      this.selDrag = {
        pointerId: event.pointerId,
        anchor: extend ? this.edgeAnchor : point.edge,
        lap: point.lap,
        startX: event.clientX,
        startY: event.clientY,
        x: event.clientX,
        y: event.clientY,
        moved: extend,
      };
      if (extend)
        this.setEdges(this.selDrag.anchor, point.edge, point.atLineEnd);
      // A feature waits for the click, which picks it.
      else if (!onFeature)
        this.setEdges(point.edge, point.edge, point.atLineEnd);
    });
    this.listen(document, "pointermove", (event) => {
      const drag = this.selDrag;
      if (!drag || event.pointerId !== drag.pointerId) return;
      drag.x = event.clientX;
      drag.y = event.clientY;
      if (
        !drag.moved &&
        Math.hypot(drag.x - drag.startX, drag.y - drag.startY) < DRAG_START_PX
      )
        return;
      drag.moved = true;
      // Captured only once it is a drag, so that a click still reaches the
      // feature under it.
      if (!this.seqEl.hasPointerCapture(event.pointerId))
        this.seqEl.setPointerCapture(event.pointerId);
      this.dragTo(drag.x, drag.y);
      this.autoScroll();
    });
    const endSelecting = (event) => {
      const drag = this.selDrag;
      if (!drag || event.pointerId !== drag.pointerId) return;
      this.selDrag = null;
      cancelAnimationFrame(this.scrollFrame);
      this.scrollFrame = 0;
      if (drag.moved) this.suppressClick = true;
      if (this.looping) {
        this.wrapScroll();
        this.updateViewRange();
      }
    };
    this.listen(document, "pointerup", endSelecting);
    this.listen(document, "pointercancel", endSelecting);
    this.listen(this.seqEl, "scroll", () => this.onScroll(), {
      passive: true,
    });

    const toggles = [
      [this.showFeatures, "features"],
      [this.showTranslation, "translation"],
      [this.showBoth, "bothStrands"],
    ];
    for (const [input, name] of toggles) {
      this.listen(input, "change", () => {
        prefs[name] = input.checked;
        savePrefs();
        this.renderSequence(true);
      });
    }
    this.listen(this.findInput, "input", () => this.runFind());
    this.listen(this.findInput, "keydown", (event) => {
      if (event.key === "Enter") {
        event.preventDefault();
        if (this.goTarget) this.goTo(this.goTarget);
        else this.stepFind(event.shiftKey ? -1 : 1);
      } else if (event.key === "Escape") {
        this.findInput.value = "";
        this.runFind();
      }
    });

    for (const [name, drop] of Object.entries(this.drops)) {
      this.listen(drop.button, "click", () => this.toggleDrop(name));
      this.listen(drop.pop, "keydown", (event) => {
        const items = [
          ...drop.pop.querySelectorAll(
            "button:not(:disabled), input:not(:disabled)",
          ),
        ];
        const at = items.indexOf(document.activeElement);
        if (event.key === "ArrowDown" || event.key === "ArrowUp") {
          event.preventDefault();
          const step = event.key === "ArrowDown" ? 1 : -1;
          items[(at + step + items.length) % items.length]?.focus();
        } else if (event.key === "Escape" || event.key === "Tab") {
          if (event.key === "Escape") event.preventDefault();
          this.closeDrops();
          if (event.key === "Escape")
            drop.button.focus({ preventScroll: true });
        }
      });
    }
    this.listen(document, "pointerdown", (event) => {
      for (const drop of Object.values(this.drops))
        if (!drop.pop.hidden && !drop.el.contains(event.target))
          this.closeDrops();
    });
    this.listen(this.undoBtn, "click", () => this.stepHistory(false));
    this.listen(this.zoomInBtn, "click", () => this.zoomBy(ZOOM_STEP));
    this.listen(this.zoomOutBtn, "click", () => this.zoomBy(1 / ZOOM_STEP));
    this.listen(
      this.seqEl,
      "wheel",
      (event) => {
        if (!(event.ctrlKey || event.metaKey) || this.mode !== "viewer") return;
        if (!this.data) return;
        event.preventDefault();
        const point = this.pointAt(event.clientX, event.clientY);
        this.zoomBy(
          event.deltaY < 0 ? ZOOM_STEP : 1 / ZOOM_STEP,
          point?.position ?? null,
        );
      },
      { passive: false },
    );
    this.listen(this.basesBtn, "click", () => this.toggleEditing());
    this.listen(this.markBtn, "click", () => this.sendEdit({ action: "mark" }));
    this.listen(this.saveBtn, "click", () =>
      this.clickPageButton(this.data?.tools?.genbank),
    );
    new MutationObserver(() => this.fitFindCount()).observe(this.findCount, {
      childList: true,
      characterData: true,
      subtree: true,
    });
    this.listen(this.copyDnaBtn, "click", () => {
      if (this.selected)
        this.copy(this.featureDna(this.selected), this.copyDnaBtn);
    });
    this.listen(this.copyProteinBtn, "click", () => {
      const protein = this.selected?.translation?.protein;
      if (protein) this.copy(protein.replace(/\*$/, ""), this.copyProteinBtn);
    });
    this.listen(this.addBtn, "click", () => this.requestAdd());
    this.listen(this.editBtn, "click", () => {
      this.editPicked();
    });
    this.listen(this.deleteBtn, "click", () => {
      if (this.selected) this.deleteFeatures([this.selected.id]);
    });
    this.listen(this.redoBtn, "click", () => this.stepHistory(true));

    // Right-click: a feature's menu, a search match's, the selected bases',
    // or the base's under the pointer. In the sequence and the maps it is
    // always the viewer's menu, wherever the pointer is (between lines, on a
    // line number, on the translation); Shift + right-click gives the
    // browser's own.
    const contextMenu = (event) => {
      if (this.mode !== "viewer" || !this.data || event.shiftKey) return;
      const holder = event.target.closest?.("[data-feature]");
      const feature = holder
        ? this.features.find(
            (item) => item.id === Number(holder.dataset.feature),
          ) || null
        : null;
      // The base right under the pointer (bases or other strand), if any.
      const position =
        !feature && this.seqEl.contains(event.target)
          ? this.positionAt(event.target, event.clientX, event.clientY)
          : null;
      const sel = this.selRange;
      const onSelection =
        sel !== null &&
        (position === null || (position >= sel[0] && position <= sel[1]));
      const hit = feature || onSelection ? null : this.hitAt(position);
      if (
        this.openMenu(event.clientX, event.clientY, {
          feature,
          hit,
          position: onSelection ? null : position,
          hint: true,
        })
      )
        event.preventDefault();
    };
    this.listen(this.seqEl, "contextmenu", contextMenu);
    this.listen(this.mapEl, "contextmenu", contextMenu);
    this.listen(this.circEl, "contextmenu", contextMenu);
    this.listen(this.seqEl, "keydown", (event) => {
      if (this.mode !== "viewer" || !this.data) return;
      const modifier = event.ctrlKey || event.metaKey;
      const key = event.key.toLowerCase();
      if (
        modifier &&
        !event.altKey &&
        ["=", "+", "-", "_", "0"].includes(key)
      ) {
        event.preventDefault();
        if (key === "0") this.setZoom(null);
        else
          this.zoomBy(key === "-" || key === "_" ? 1 / ZOOM_STEP : ZOOM_STEP);
        return;
      }
      if (
        event.key === "ContextMenu" ||
        (event.shiftKey && event.key === "F10")
      ) {
        const box = this.seqEl.getBoundingClientRect();
        const hit =
          !this.selected && !this.selRange && this.hits[this.hitIndex]
            ? this.hitIndex
            : null;
        if (
          this.openMenu(box.left + 24, box.top + 24, {
            feature: this.selected,
            hit,
          })
        )
          event.preventDefault();
      } else if (
        (event.key === "/" && !modifier && !event.altKey) ||
        (key === "f" && modifier && !event.altKey && !event.shiftKey)
      ) {
        event.preventDefault();
        this.findInput.focus();
        this.findInput.select();
      } else if (modifier && !event.altKey && key === "a") {
        event.preventDefault();
        this.setSelection(1, this.shownLength);
      } else if (modifier && !event.altKey && key === "c") {
        const bases = this.copyTarget();
        if (!bases) return;
        event.preventDefault();
        this.copy(bases, this.copyBtn);
      } else if (event.key === "Escape") {
        // One thing at a time: selected bases or a picked feature, then the
        // translation shown.
        if (this.selRange || this.selected) {
          event.preventDefault();
          if (this.edgeFocus !== null) this.setSelection(null);
          else {
            this.unpick();
            this.paintSelection();
            this.updateStatus();
          }
        } else if (this.translated) {
          event.preventDefault();
          this.translated = null;
          this.renderSequence(true);
        }
      } else if (event.key === "Enter" && !modifier && !event.altKey) {
        if (!this.selected || !this.editable) return;
        event.preventDefault();
        this.editPicked();
      } else if (event.key === "Delete" || event.key === "Backspace") {
        if (!this.editable || modifier) return;
        event.preventDefault();
        if (this.selected) {
          if (event.repeat) return;
          if (this.editingBases()) this.askWhatToDelete(this.selected);
          else this.deleteFeatures([this.selected.id]);
        } else if (this.editingBases())
          this.deleteBases(event.key === "Backspace");
        else if (this.selRange) this.sayLocked();
      } else if (
        key.length === 1 &&
        /[a-z]/.test(key) &&
        !modifier &&
        !event.altKey &&
        this.editable
      ) {
        // Streamlit's own shortcuts (R, C) are letters too.
        event.preventDefault();
        event.stopPropagation();
        const letter = key.toUpperCase();
        if (!this.editingBases()) {
          if (BASE_LETTERS.has(letter)) this.sayLocked();
        } else if (BASE_LETTERS.has(letter)) this.typeBases(letter);
        else this.say(`${letter} isn't a base`);
      } else if (this.moveCaret(event)) event.preventDefault();
    });
    // Undo and redo work from anywhere on the page but a field or a dialog.
    this.listen(document, "keydown", (event) => {
      const key = event.key.toLowerCase();
      if (!(event.ctrlKey || event.metaKey) || event.altKey) return;
      if (key !== "z" && key !== "y") return;
      if (this.mode !== "viewer" || !this.editable || !this.root.isConnected)
        return;
      const target = event.target;
      if (
        target instanceof HTMLElement &&
        (target.isContentEditable ||
          target.closest(
            'input, textarea, select, [role="dialog"], [data-baseweb="popover"]',
          ))
      )
        return;
      event.preventDefault();
      this.stepHistory(key === "y" || event.shiftKey);
    });
    this.listen(this.menu, "keydown", (event) => {
      const buttons = [...this.menu.querySelectorAll("button:not(:disabled)")];
      const at = buttons.indexOf(document.activeElement);
      if (event.key === "ArrowDown" || event.key === "ArrowUp") {
        event.preventDefault();
        const step = event.key === "ArrowDown" ? 1 : -1;
        buttons[(at + step + buttons.length) % buttons.length]?.focus();
      } else if (event.key === "Escape" || event.key === "Tab") {
        event.preventDefault();
        this.closeMenu();
        this.seqEl.focus({ preventScroll: true });
      }
    });
    this.listen(document, "pointerdown", (event) => {
      if (this.menuOpen && !this.menu.contains(event.target)) this.closeMenu();
    });

    // Copy from the browser's menu bar while the sequence has the focus.
    this.listen(document, "copy", (event) => {
      if (!this.data || document.activeElement !== this.seqEl) return;
      const bases = this.copyTarget();
      if (!bases) return;
      event.clipboardData.setData("text/plain", bases);
      event.preventDefault();
    });

    this.listen(document, "cut", (event) => {
      if (!this.data || document.activeElement !== this.seqEl) return;
      if (!this.selRange) return;
      event.clipboardData.setData("text/plain", this.selectedBases());
      event.preventDefault();
      if (this.editingBases()) this.deleteBases(false);
      else this.sayLocked();
    });
    this.listen(document, "paste", (event) => {
      if (!this.data || document.activeElement !== this.seqEl) return;
      event.preventDefault();
      if (!this.editingBases()) {
        this.sayLocked();
        return;
      }
      const { bases, problem } = readPaste(
        event.clipboardData.getData("text/plain"),
      );
      if (problem) this.say(problem);
      else {
        this.run.edge = null; // a step of its own
        this.typeBases(bases);
        this.run.edge = null;
      }
    });
    // About to go somewhere else on the page: send what is typed first.
    this.listen(
      document,
      "pointerdown",
      (event) => {
        if (!this.root.contains(event.target)) this.sendPending();
      },
      true,
    );

    // Reverse-complement: the page saves it with the sequence and reruns.
    this.listen(this.rcInput, "change", () => {
      if (!this.setTrigger || !this.data) return;
      this.rcInput.disabled = true;
      const { record } = this.data;
      const { checked } = this.rcInput;
      this.whenSaved(() =>
        this.setTrigger?.("orientation", {
          record,
          reverse_complement: checked,
          at: Date.now(),
        }),
      );
    });

    // Panes: tabs, hide or show, and the divider above the bottom pane.
    this.listen(this.tabStrip, "click", (event) => {
      const button = event.target.closest?.(".abi-tv-tab");
      if (button) this.showTab(button.dataset.tab);
    });
    this.listen(this.collapseBtn, "click", () => this.toggleBottom());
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
      this.setBottomHeight(drag.height - (event.clientY - drag.y));
    });
    const endDivider = () => {
      if (!this.dividerDrag) return;
      this.dividerDrag = null;
      savePrefs();
    };
    this.listen(this.dividerEl, "pointerup", endDivider);
    this.listen(this.dividerEl, "pointercancel", endDivider);
    this.listen(this.dividerEl, "dblclick", () => this.toggleBottom());
    this.listen(this.dividerEl, "keydown", (event) => {
      if (event.key !== "ArrowUp" && event.key !== "ArrowDown") return;
      event.preventDefault();
      prefs.bottomOpen = true;
      const step = event.key === "ArrowUp" ? 24 : -24;
      this.setBottomHeight(this.bottomEl.offsetHeight + step);
      savePrefs();
    });
    this.listen(window, "resize", () => this.fitToWindow());

    this.resizeObserver = new ResizeObserver(() => {
      if (!this.data) return;
      this.fitToWindow();
      this.renderSequence(false);
      this.setupLoop();
    });
    this.resizeObserver.observe(this.seqEl);
    this.resizeObserver.observe(this.root);
  }
}

export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  let viewer = viewers.get(parentElement);
  if (!viewer) {
    viewer = new SequenceViewer(parentElement);
    viewers.set(parentElement, viewer);
  }
  viewer.update(data, setTriggerValue);
  return () => {
    viewer.destroy();
    viewers.delete(parentElement);
  };
}
