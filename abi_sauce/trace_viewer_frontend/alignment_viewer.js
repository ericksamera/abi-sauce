// abi-sauce alignment viewer: reads against a reference (or each other), like
// a contig view. Rows: the reference's features and their translation, the
// reference, the consensus with an agreement bar, and each read as a small
// electropherogram over its bases. Disagreements are stepped through with
// ‹ › or picked from the table; "Whole alignment" shows coverage and the reads
// as bars. Where an indel or a new stop moves a coding feature off the
// reference's codon grid, a frame lane translates the consensus in its own
// frame, or, when the reads make different proteins, each read gets its own
// frame strip; "Protein by read" lists what each read makes. Mounted with
// st.components.v2 (isolate_styles=False). Columns are 0-based; reference
// positions 1-based.
//
// Right-click a base (or press Shift+F10, or the ⋯ button) for the base menu:
// open a read in the Sequence Viewer at that base, open another read there,
// trim the read before or after the base, or copy. It sends "open_read"
// ({source, strand, index, column, position, where, call}) and "trim_read"
// ({source, strand, index, side}); index is a 0-based base index of the whole
// read on the alignment's strand (row.read.kept[0] + the row's query index).
// data.focus ({column, position, nonce}) selects and centres a column once.

const PREFS_KEY = "abi-sauce.alignment-viewer.v1";
const GUTTER = 176;
const MIN_COL = 4;
const MAX_COL = 24;
const LETTER_MIN_COL = 8;
const ROW = Object.freeze({
  ruler: 18,
  lane: 16,
  reference: 20,
  consensus: 20,
  identity: 6,
  trace: 44,
  heading: 24,
  bases: 18,
  gap: 8,
  pad: 8,
});
const WHOLE = Object.freeze({
  ruler: 18,
  lane: 12,
  coverage: 36,
  consensus: 10,
  read: 22,
  pad: 10,
});
const OVERVIEW_HEIGHT = 46;
// Panes (the Alignments page): the viewer fills the window below its top, as
// the trace viewer does, so the page itself doesn't scroll. The reads scroll
// in the main pane under the ruler, features, reference and consensus, which
// stay put; a bottom pane holds Protein by sample, the disagreements and
// Alleles by sample as tabs. Without panes (the Assembly page) the canvas is
// as tall as its rows and the tables follow it.
const FILL_GAP = 12;
const MIN_FILL_HEIGHT = 560;
const MIN_MAIN_HEIGHT = 200;
const MIN_BOTTOM_HEIGHT = 96;
const DEFAULT_BOTTOM_SHARE = 0.32;
// How tall a trace gets when there is room to spare.
const MAX_TRACE_HEIGHT = 240;
const BOTTOM_TABS = ["proteins", "disagreements", "alleles", "tree"];
// The ⋯ at the end of a read's name, which opens its menu: this wide.
const MENU_DOTS = 22;
const LOW_QUALITY_DEFAULT = 20;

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
const KIND = Object.freeze({
  variant: { label: "Variant", tone: "error", colour: "#ef4444" },
  unconfirmed: { label: "One read", tone: "info", colour: "#60a5fa" },
  read_error: { label: "Read error", tone: "warning", colour: "#f59e0b" },
  ambiguous: { label: "Ambiguous", tone: "warning", colour: "#a78bfa" },
  split: { label: "Split", tone: "split", colour: "#a855f7" },
  difference: { label: "Difference", tone: "error", colour: "#ef4444" },
  conflict: { label: "Conflict", tone: "warning", colour: "#f59e0b" },
  // An assembly's disagreements, judged from the consensus votes.
  unresolved: { label: "N", plural: "N", tone: "split", colour: "#a78bfa" },
  mixed: {
    label: "Mixed base",
    plural: "mixed bases",
    tone: "info",
    colour: "#2dd4bf",
  },
  possible_mixed: {
    label: "Possible mixed base",
    plural: "possible mixed bases",
    tone: "info",
    colour: "#2dd4bf",
  },
  against: {
    label: "Against",
    plural: "against",
    tone: "warning",
    colour: "#f59e0b",
  },
  outvoted: {
    label: "Outvoted",
    plural: "outvoted",
    tone: "neutral",
    colour: "#9ca3af",
  },
  no_vote: {
    label: "No vote",
    plural: "no vote",
    tone: "neutral",
    colour: "#9ca3af",
  },
  weak: {
    label: "Weak call",
    plural: "weak calls",
    tone: "neutral",
    colour: "#9ca3af",
  },
});
// Disagreements counted but not stepped through ("Worth a look").
const SKIPPED = new Set(["outvoted", "no_vote", "weak"]);
const MIXED = Object.freeze({
  R: "AG",
  Y: "CT",
  S: "CG",
  W: "AT",
  K: "GT",
  M: "AC",
});

function kindCount(kind, count) {
  const entry = KIND[kind];
  const label = entry.label === "N" ? "N" : entry.label.toLowerCase();
  if (count === 1) return `1 ${label}`;
  return `${count} ${entry.plural ?? `${label}s`}`;
}

const INSERT_COLOUR = "#a78bfa";
const FLAG_COLOUR = "#f59e0b";
const STOP_COLOUR = "#dc2626";
const PROTEIN_PILL = Object.freeze({
  frameshift: "error",
  nonsense: "error",
  in_frame: "ok",
  missense: "warning",
  synonymous: "neutral",
  same: "neutral",
});

const viewers = new WeakMap();
const viewStates = new Map();
// Per alignment: which reads are shown ({mode: "sample"|"read"|"hide", ...}).
const rowFilters = new Map();
const appliedFocus = new Set();
// Per alignment: the Samples tab's root ("mid" or a tip's index).
const treeRoots = new Map();
const AROUND = 25; // "Copy consensus around here": this many columns either side
const prefs = loadPrefs();

function loadPrefs() {
  const defaults = {
    traces: true,
    translation: true,
    dots: false,
    varying: true,
    sampleProtein: true,
    col: 12,
    zoom: "bases",
    stepAll: false,
    bottom: null,
    bottomOpen: true,
    bottomTab: "proteins",
    treeBeside: "names",
    treeValues: "identity",
    treeMerge: true,
  };
  try {
    const stored = JSON.parse(localStorage.getItem(PREFS_KEY) || "{}");
    const bottom = Number(stored.bottom);
    return {
      traces: stored.traces !== false,
      translation: stored.translation !== false,
      dots: stored.dots === true,
      varying: stored.varying !== false,
      sampleProtein: stored.sampleProtein !== false,
      col: clamp(Number(stored.col) || defaults.col, MIN_COL, MAX_COL),
      zoom: stored.zoom === "whole" ? "whole" : "bases",
      stepAll: stored.stepAll === true,
      bottom: Number.isFinite(bottom) && bottom > 0 ? bottom : null,
      bottomOpen: stored.bottomOpen !== false,
      // A built-in tab, or a page's own table ("table:<id>").
      bottomTab:
        BOTTOM_TABS.includes(stored.bottomTab) ||
        /^table:[\w.-]{1,40}$/.test(stored.bottomTab || "")
          ? stored.bottomTab
          : defaults.bottomTab,
      // The Samples tab: what sits beside the tree, the matrix's values, and
      // identical samples as one tip.
      treeBeside: ["names", "groups", "matrix"].includes(stored.treeBeside)
        ? stored.treeBeside
        : "names",
      treeValues:
        stored.treeValues === "differences" ? "differences" : "identity",
      treeMerge: stored.treeMerge !== false,
    };
  } catch {
    return defaults;
  }
}

function savePrefs() {
  try {
    localStorage.setItem(PREFS_KEY, JSON.stringify(prefs));
  } catch {
    // Ignore: preferences then last for this tab only.
  }
}

function clamp(value, lo, hi) {
  return Math.max(lo, Math.min(hi, value));
}

const fmt = (number) => number.toLocaleString("en-US");

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

// A quick 32-bit hash (FNV-1a) of a string, to notice changed rows.
function hashText(text) {
  let hash = 0x811c9dc5;
  for (let i = 0; i < text.length; i += 1) {
    hash ^= text.charCodeAt(i);
    hash = Math.imul(hash, 0x01000193);
  }
  return hash >>> 0;
}

function decodeBytes(b64) {
  const binary = atob(b64 || "");
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i += 1) bytes[i] = binary.charCodeAt(i);
  return bytes;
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

function luminance({ r, g, b }) {
  return (0.2126 * r + 0.7152 * g + 0.0722 * b) / 255;
}

function niceStep(pixelsPerUnit, minPixels) {
  for (const step of [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]) {
    if (step * pixelsPerUnit >= minPixels) return step;
  }
  return 10000;
}

const TEMPLATE = `
  <div class="abi-av-proteins" hidden>
    <div class="abi-av-proteins-title"><span class="abi-av-proteins-name">Protein by sample </span><span class="abi-av-sub abi-av-proteins-note"></span></div>
    <div class="abi-av-tablewrap">
      <table class="abi-av-table">
        <thead><tr><th scope="col">Samples</th><th scope="col">Feature</th><th scope="col">Protein change</th><th scope="col">Protein</th><th scope="col">Caused by</th></tr></thead>
        <tbody></tbody>
      </table>
    </div>
  </div>
  <div class="abi-av-viewbar" role="status" hidden>
    <span class="abi-av-viewbar-text"></span>
    <button type="button" class="abi-tv-btn abi-av-showall">Show all reads</button>
  </div>
  <div class="abi-tv-toolbar abi-av-toolbar">
    <div class="abi-av-seg" role="group" aria-label="Zoom">
      <button type="button" class="abi-av-segbtn" data-zoom="bases">Bases</button>
      <button type="button" class="abi-av-segbtn" data-zoom="whole">Whole alignment</button>
    </div>
    <button type="button" class="abi-tv-btn abi-av-narrower" aria-label="Narrower columns" title="Narrower columns (−)">−</button>
    <button type="button" class="abi-tv-btn abi-av-wider" aria-label="Wider columns" title="Wider columns (+)">+</button>
    <label class="abi-tv-ctl"><input type="checkbox" class="abi-av-show-traces">Traces</label>
    <label class="abi-tv-ctl abi-av-if-coding"><input type="checkbox" class="abi-av-show-translation">Translation</label>
    <label class="abi-tv-ctl abi-av-if-coding" title="A row of amino acids above each read: its sample's protein, read in the sample's own frame"><input type="checkbox" class="abi-av-show-sample-protein">Each sample's protein</label>
    <label class="abi-tv-ctl"><input type="checkbox" class="abi-av-show-dots">Dots for agreeing bases</label>
    <button type="button" class="abi-tv-btn abi-av-export" title="Save the alignment as a picture: PNG for slides and notes, SVG to edit for a figure">Export view</button>
    <span class="abi-tv-spacer"></span>
    <div class="abi-av-navgroup">
      <div class="abi-av-seg abi-av-step" role="group" aria-label="Disagreements to step through" hidden>
        <button type="button" class="abi-av-stepbtn" data-step="look"></button>
        <button type="button" class="abi-av-stepbtn" data-step="all" title="Every column where the reads show more than one letter"></button>
      </div>
      <button type="button" class="abi-tv-btn abi-av-prev" aria-label="Previous disagreement" title="Previous disagreement (P)">‹</button>
      <span class="abi-av-counter" role="status"></span>
      <button type="button" class="abi-tv-btn abi-av-next" aria-label="Next disagreement" title="Next disagreement (N)">›</button>
    </div>
  </div>
  <canvas class="abi-av-overview" aria-label="Overview: drag to move along the alignment"></canvas>
  <div class="abi-av-main">
    <canvas class="abi-av-canvas" tabindex="0" aria-label="Alignment: click a column for its details, drag to move, arrow keys to step"></canvas>
    <div class="abi-av-spacer"></div>
  </div>
  <div class="abi-tv-status abi-av-status">
    <span class="abi-av-badge"></span>
    <span class="abi-av-where"></span>
    <span class="abi-av-detail"></span>
    <span class="abi-tv-spacer"></span>
    <span class="abi-av-feedback" role="status"></span>
    <button type="button" class="abi-tv-btn abi-av-open" hidden>Open in Sequence Viewer</button>
    <button type="button" class="abi-tv-btn abi-av-more" aria-haspopup="menu" aria-label="Base menu for this column" title="Base menu (Shift+F10)" hidden>⋯</button>
  </div>
  <div class="abi-av-alleles" hidden></div>
  <p class="abi-av-sub abi-av-trimmed-note" hidden></p>
  <div class="abi-av-tablewrap">
    <table class="abi-av-table abi-av-disagreements">
      <thead><tr><th scope="col">Position</th><th scope="col">Reference</th><th scope="col">Consensus</th><th scope="col">Reads</th><th scope="col">Feature</th><th scope="col">Effect</th><th scope="col">Call</th></tr></thead>
      <tbody></tbody>
    </table>
  </div>
  <div class="abi-av-samples" hidden>
    <div class="abi-av-samples-head">
      <div class="abi-av-proteins-title">Alleles by sample</div>
      <span class="abi-tv-spacer"></span>
      <div class="abi-av-seg abi-av-grouping" role="group" aria-label="Reads that share a sample name" hidden>
        <button type="button" class="abi-av-segbtn" data-grouping="name" title="Reads that share a sample name are one sample">By sample name</button>
        <button type="button" class="abi-av-segbtn" data-grouping="read" title="Every read is its own sample">Each read</button>
      </div>
      <label class="abi-tv-ctl"><input type="checkbox" class="abi-av-only-varying">Only sites where samples differ</label>
    </div>
    <div class="abi-av-sub abi-av-samples-note"></div>
    <div class="abi-av-tablewrap">
      <table class="abi-av-table abi-av-matrix">
        <thead></thead>
        <tbody></tbody>
      </table>
    </div>
  </div>
  <div class="abi-av-tree" hidden>
    <div class="abi-av-tree-head">
      <div class="abi-av-seg abi-av-grouping" role="group" aria-label="Reads that share a sample name" hidden>
        <button type="button" class="abi-av-segbtn" data-grouping="name" title="Reads that share a sample name are one sample">By sample name</button>
        <button type="button" class="abi-av-segbtn" data-grouping="read" title="Every read is its own sample">Each read</button>
      </div>
      <div class="abi-av-seg" role="group" aria-label="Beside the tree">
        <button type="button" class="abi-av-segbtn" data-tree-beside="names" title="The tree large, with each tip's name">Names</button>
        <button type="button" class="abi-av-segbtn" data-tree-beside="groups">Groups</button>
        <button type="button" class="abi-av-segbtn" data-tree-beside="matrix">Identity matrix</button>
      </div>
      <div class="abi-av-seg abi-av-tree-values" role="group" aria-label="Values in the matrix">
        <button type="button" class="abi-av-segbtn" data-tree-values="identity">% identity</button>
        <button type="button" class="abi-av-segbtn" data-tree-values="differences">Differences</button>
      </div>
      <div class="abi-av-seg abi-av-tree-merge" role="group" aria-label="Identical samples">
        <button type="button" class="abi-av-segbtn" data-tree-merge="one" title="Samples identical over the bases they share are one tip">One tip</button>
        <button type="button" class="abi-av-segbtn" data-tree-merge="each">Each</button>
      </div>
      <label class="abi-tv-ctl">Root <select class="abi-av-tree-root"></select></label>
      <span class="abi-av-tree-findbox">
        <input type="search" class="abi-av-tree-find" placeholder="Find a sample" aria-label="Find a sample" spellcheck="false" autocomplete="off">
        <span class="abi-av-sub abi-av-tree-found" role="status"></span>
      </span>
      <span class="abi-tv-spacer"></span>
      <button type="button" class="abi-tv-btn abi-av-tree-expand" title="Over the whole window (Esc closes)">⤢ Expand</button>
      <span class="abi-av-tree-downloads">
        <button type="button" class="abi-tv-btn" data-tree-download="newick" title="The tree as rooted here, every sample by its full name (identical ones on zero-length branches), for FigTree, iTOL or R">Newick</button>
        <button type="button" class="abi-tv-btn" data-tree-download="csv" title="% identity or differences between every pair of samples, by full name, in the tree's order">Matrix CSV</button>
        <button type="button" class="abi-tv-btn" data-tree-download="svg" title="The tree as a figure">Tree SVG</button>
      </span>
    </div>
    <div class="abi-av-sub abi-av-tree-note"></div>
    <div class="abi-av-tree-body">
      <div class="abi-av-tree-figure"></div>
      <div class="abi-av-tree-side">
        <table class="abi-av-table abi-av-tree-table"><thead></thead><tbody></tbody></table>
      </div>
    </div>
    <div class="abi-av-tree-detail" role="status"></div>
  </div>
  <div class="abi-tv-divider abi-av-divider" role="separator" aria-orientation="horizontal" tabindex="0" aria-label="Resize the bottom pane" title="Drag to resize the bottom pane. Double-click to hide or show it." hidden><i></i></div>
  <div class="abi-tv-bottom abi-av-bottom" hidden>
    <div class="abi-tv-tabs" role="tablist" aria-label="About this alignment">
      <button type="button" role="tab" class="abi-tv-tab" data-tab="proteins">Protein by sample</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="disagreements">Disagreements</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="alleles">Alleles by sample</button>
      <button type="button" role="tab" class="abi-tv-tab" data-tab="tree">Samples</button>
      <span class="abi-tv-spacer"></span>
      <button type="button" class="abi-tv-btn abi-tv-collapse" aria-expanded="true"></button>
    </div>
    <div class="abi-tv-panel" data-panel="proteins" role="tabpanel"></div>
    <div class="abi-tv-panel" data-panel="disagreements" role="tabpanel"></div>
    <div class="abi-tv-panel" data-panel="alleles" role="tabpanel"></div>
    <div class="abi-tv-panel" data-panel="tree" role="tabpanel"></div>
  </div>
  <div class="abi-tv abi-av abi-av-tree-modal" role="dialog" aria-modal="true" aria-label="Samples" hidden>
    <div class="abi-av-tree-modal-box">
      <div class="abi-av-tree-modal-head">
        <span class="abi-av-tree-modal-title"></span>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-av-tree-modal-close" aria-label="Close" title="Close (Esc)">✕</button>
      </div>
      <div class="abi-av-tree-modal-slot"></div>
    </div>
  </div>
  <div class="abi-tv-menu abi-av-menu" role="menu" hidden></div>
  <span class="abi-tv-probe"></span>
`;

class AlignmentViewer {
  constructor(parent) {
    this.root = el("div", "abi-tv abi-av");
    this.root.innerHTML = TEMPLATE;
    parent.appendChild(this.root);
    const $ = (selector) => this.root.querySelector(selector);
    this.overview = $(".abi-av-overview");
    this.overviewCtx = this.overview.getContext("2d");
    this.mainEl = $(".abi-av-main");
    this.canvas = $(".abi-av-canvas");
    this.canvas.setAttribute(
      "aria-label",
      "Alignment: click a base to pick its read and column, drag to move, left and right arrows for columns, up and down for reads, Escape to clear, Shift+F10 for the base menu",
    );
    this.ctx = this.canvas.getContext("2d");
    this.counterEl = $(".abi-av-counter");
    this.viewBar = $(".abi-av-viewbar");
    this.viewBarText = $(".abi-av-viewbar-text");
    this.showAllBtn = $(".abi-av-showall");
    this.stepGroup = $(".abi-av-step");
    this.stepBtns = [...this.root.querySelectorAll(".abi-av-stepbtn")];
    this.prevBtn = $(".abi-av-prev");
    this.nextBtn = $(".abi-av-next");
    this.narrowerBtn = $(".abi-av-narrower");
    this.widerBtn = $(".abi-av-wider");
    // Only the zoom's own: the Samples tab has segment buttons too.
    this.zoomBtns = [
      ...this.root.querySelectorAll(".abi-av-segbtn[data-zoom]"),
    ];
    this.showTraces = $(".abi-av-show-traces");
    this.showTranslation = $(".abi-av-show-translation");
    this.showDots = $(".abi-av-show-dots");
    this.exportBtn = $(".abi-av-export");
    this.exportPanel = null;
    this.showSampleProtein = $(".abi-av-show-sample-protein");
    this.badgeEl = $(".abi-av-badge");
    this.whereEl = $(".abi-av-where");
    this.detailEl = $(".abi-av-detail");
    this.openBtn = $(".abi-av-open");
    this.moreBtn = $(".abi-av-more");
    this.feedbackEl = $(".abi-av-feedback");
    this.menu = $(".abi-av-menu");
    this.tableWrap = $(".abi-av-tablewrap");
    this.tableBody = $(".abi-av-disagreements tbody");
    this.trimmedNote = $(".abi-av-trimmed-note");
    this.allelesEl = $(".abi-av-alleles");
    this.samplesEl = $(".abi-av-samples");
    this.treeEl = $(".abi-av-tree");
    this.treeNote = $(".abi-av-tree-note");
    this.treeFigure = $(".abi-av-tree-figure");
    this.treeTable = $(".abi-av-tree-table");
    this.treeDetail = $(".abi-av-tree-detail");
    this.treeRootSelect = $(".abi-av-tree-root");
    this.treeExpandBtn = $(".abi-av-tree-expand");
    this.treeFind = $(".abi-av-tree-find");
    this.treeFound = $(".abi-av-tree-found");
    this.treeBody = $(".abi-av-tree-body");
    this.treeSide = $(".abi-av-tree-side");
    // Find a sample: the rows that match, and which one is shown.
    this.treeMatches = [];
    this.treeMatchAt = -1;
    this.treeModal = $(".abi-av-tree-modal");
    this.treeModalSlot = $(".abi-av-tree-modal-slot");
    this.treeModalTitle = $(".abi-av-tree-modal-title");
    this.treeModalClose = $(".abi-av-tree-modal-close");
    this.treeModalOpen = false;
    this.groupingSwitches = [...this.root.querySelectorAll(".abi-av-grouping")];
    this.tree = null;
    // What the Samples tab has picked: {tip} or {pair: [a, b]} (tip indices).
    this.treePick = null;
    // A tab the page asks to open first (Compare assemblies: the tree).
    this.tabOverride = null;
    this.samplesNote = $(".abi-av-samples-note");
    this.samplesHead = $(".abi-av-samples-head");
    this.onlyVarying = $(".abi-av-only-varying");
    this.matrixHead = $(".abi-av-matrix thead");
    this.matrixBody = $(".abi-av-matrix tbody");
    this.proteinsEl = $(".abi-av-proteins");
    this.proteinBody = $(".abi-av-proteins tbody");
    this.proteinNote = $(".abi-av-proteins-note");
    this.probe = $(".abi-tv-probe");
    this.toolbarEl = $(".abi-av-toolbar");
    this.statusEl = $(".abi-av-status");
    this.spacerEl = $(".abi-av-spacer");
    this.disagreementsWrap = this.tableBody.closest(".abi-av-tablewrap");
    this.dividerEl = $(".abi-av-divider");
    this.bottomEl = $(".abi-av-bottom");
    this.collapseBtn = $(".abi-av-bottom .abi-tv-collapse");
    this.tabButtons = [
      ...this.root.querySelectorAll(".abi-av-bottom .abi-tv-tab"),
    ];
    this.panels = Object.fromEntries(
      [...this.root.querySelectorAll(".abi-av-bottom .abi-tv-panel")].map(
        (panel) => [panel.dataset.panel, panel],
      ),
    );
    // Panes: set from the payload (see setPanes).
    this.panes = false;
    this.fillHeight = 0;
    this.viewHeight = 0;
    this.scrollY = 0;
    this.bottomWanted = null;
    this.proteinCount = 0;
    // The page's own tables, as more tabs (see renderPageTables).
    this.pageTables = [];
    this.tabStrip = $(".abi-av-bottom .abi-tv-tabs");
    this.dividerDrag = null;
    this.lastPointer = null;

    this.data = null;
    this.signature = null;
    this.setTrigger = null;
    this.offset = 0;
    this.selected = null;
    this.current = -1;
    this.allDisagreements = [];
    this.disagreements = [];
    this.skipped = [];
    this.skippedColumns = new Set();
    this.canStep = false;
    this.judged = null;
    this.hiddenRows = new Set();
    this.hiddenOnly = 0;
    this.rowFilter = null;
    this.removeInfo = null;
    this.frame = 0;
    this.listeners = [];
    this.drag = null;
    // Which read you're on: the one pointed at, the one picked, and a sample
    // pointed at in Alleles by sample.
    this.hoverRow = null;
    this.selectedRow = null;
    this.hoverSample = null;
    // The disagreement the reads are ordered by (see rowOrder).
    this.orderItem = null;
    // The bottom pane opened or closed for this alignment only, or null.
    this.paneOverride = null;
    // Samples pointed at in the Samples tab (a tip may be several).
    this.hoverSamples = null;

    this.showTraces.checked = prefs.traces;
    this.showTranslation.checked = prefs.translation;
    this.showDots.checked = prefs.dots;
    this.showSampleProtein.checked = prefs.sampleProtein;
    this.onlyVarying.checked = prefs.varying;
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
    clearTimeout(this.feedbackTimer);
    this.saveView();
    this.resizeObserver?.disconnect();
    this.treeResize?.disconnect();
    if (this.treeModalOpen) this.closeTreeModal();
    this.treeModal.remove();
    if (this.frame) cancelAnimationFrame(this.frame);
    for (const remove of this.listeners) remove();
    this.listeners = [];
    this.root.remove();
  }

  saveView() {
    if (!this.data) return;
    const centre = clamp(
      Math.round(this.offset + this.visibleColumns() / 2),
      0,
      this.data.length - 1,
    );
    viewStates.set(this.data.id, {
      offset: this.offset,
      selected: this.selected,
      current: this.current,
      signature: this.signature,
      ordered: this.orderItem
        ? (this.positions[this.orderItem.start] ??
          this.neighbourPosition(this.orderItem.start, -1))
        : null,
      // Positions survive a recompute (a trim, say) that moves the columns.
      centrePosition:
        this.positions[centre] ?? this.neighbourPosition(centre, -1),
      selectedPosition:
        this.selected === null ? null : this.positions[this.selected],
      // The picked read, by file: rows can come back in another order.
      selectedSource:
        this.selectedRow === null
          ? null
          : (this.rows[this.selectedRow]?.source ?? null),
    });
  }

  // ---- data -------------------------------------------------------------

  update(data, setTriggerValue) {
    this.setTrigger = setTriggerValue || null;
    if (!data || !Array.isArray(data.rows)) return;
    this.setPanes(data.panes === true);
    const signature = [
      data.id,
      data.length,
      data.consensus,
      // Spans, kept windows and a hash of the bases: a trim can change a read
      // without changing any length.
      data.rows
        .map(
          (row) =>
            `${row.source}:${row.bases.length}:${row.span}:${row.read ? row.read.kept : ""}:${hashText(row.bases)}`,
        )
        .join(","),
      data.disagreements.length,
      data.frames ? data.frames.mode : "",
      (data.proteins || []).length,
      // Reads by sample name or each on its own: the same rows, other samples.
      data.grouping ? data.grouping.by : "",
      (data.samples || []).length,
    ].join("\u0000");
    if (signature !== this.signature) {
      // An export of the alignment as it was would be stale.
      this.exportPanel?.close();
      this.saveView();
      this.signature = signature;
      this.load(data);
    } else if (this.panes) {
      // A rerun can change what sits above the viewer (a notice, say).
      this.fitToWindow();
    }
    this.applyFocus(data.focus);
    // On a first mount the page may not have laid out yet.
    if (this.panes) requestAnimationFrame(() => this.fitToWindow());
  }

  // ---- panes ----------------------------------------------------------------

  // Move the tables into the bottom pane's tabs (or back under the viewer).
  setPanes(on) {
    if (on === this.panes) return;
    this.panes = on;
    this.root.classList.toggle("abi-av-panes", on);
    this.dividerEl.hidden = !on;
    this.bottomEl.hidden = !on;
    if (on) {
      this.panels.proteins.append(this.proteinsEl);
      this.panels.disagreements.append(
        this.trimmedNote,
        this.disagreementsWrap,
      );
      this.panels.alleles.append(this.allelesEl, this.samplesEl);
      this.panels.tree.append(this.treeEl);
      // The table's note and its filter on one line.
      this.samplesHead.insertBefore(
        this.samplesNote,
        this.samplesHead.querySelector(".abi-tv-spacer"),
      );
      // Anything above the viewer changing height moves its top.
      const block = this.root.closest('[data-testid="stMainBlockContainer"]');
      if (block) this.resizeObserver?.observe(block);
    } else {
      this.root.insertBefore(this.proteinsEl, this.viewBar);
      this.statusEl.after(
        this.allelesEl,
        this.trimmedNote,
        this.disagreementsWrap,
        this.samplesEl,
        this.treeEl,
      );
      this.samplesHead.after(this.samplesNote);
      this.root.style.height = "";
      this.bottomEl.style.height = "";
      this.fillHeight = 0;
      this.viewHeight = 0;
      this.scrollY = 0;
      this.spacerEl.style.height = "";
      this.root.classList.remove("abi-tv-closed");
    }
  }

  // Fill the window from the viewer's top down, less FILL_GAP. Below
  // MIN_FILL_HEIGHT the panes keep their minimums and the page scrolls.
  fitToWindow() {
    if (!this.panes || !this.data || !this.root.isConnected) return;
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

  // The bottom pane's height; the main pane takes the rest. When every read
  // fits with room to spare, the main pane stops at the last read and the
  // bottom pane gets what's left.
  bottomIsOpen() {
    return this.paneOverride ?? prefs.bottomOpen;
  }

  setBottomOpen(open) {
    if (this.paneOverride !== null) this.paneOverride = open;
    else prefs.bottomOpen = open;
  }

  layoutPanes() {
    if (!this.panes || !this.data) return;
    const open = this.bottomIsOpen();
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
        if (node.hidden) return 0;
        const style = getComputedStyle(node);
        return (
          node.offsetHeight +
          parseFloat(style.marginTop || "0") +
          parseFloat(style.marginBottom || "0")
        );
      };
      const total = this.fillHeight || this.root.clientHeight;
      const others = [
        this.viewBar,
        this.toolbarEl,
        this.overview,
        this.statusEl,
        this.dividerEl,
      ].reduce((sum, node) => sum + outer(node), 0);
      const borders = this.mainEl.offsetHeight - this.mainEl.clientHeight;
      const room = total - others - borders;
      const wanted = prefs.bottom ?? Math.round(room * DEFAULT_BOTTOM_SHARE);
      const height = clamp(
        wanted,
        MIN_BOTTOM_HEIGHT,
        Math.max(MIN_BOTTOM_HEIGHT, room - MIN_MAIN_HEIGHT),
      );
      this.bottomWanted = height;
      const content = this.contentHeight();
      const bottom = room - height > content ? room - content : height;
      this.bottomEl.style.height = `${Math.floor(bottom)}px`;
    }
    this.sizeCanvas();
  }

  // The canvas: as tall as its rows, or (panes) as tall as the main pane,
  // held in view while a spacer under it gives the pane its scroll height.
  sizeCanvas() {
    if (!this.panes) {
      this.canvas.style.height = `${this.contentHeight()}px`;
      return;
    }
    const view = this.mainEl.clientHeight;
    if (view !== this.viewHeight) {
      this.viewHeight = view;
      this.canvas.style.height = `${view}px`;
    }
    const extra = Math.max(0, this.contentHeight() - view);
    this.spacerEl.style.height = `${extra}px`;
    if (this.mainEl.scrollTop > extra) this.mainEl.scrollTop = extra;
    this.scrollY = Math.min(this.mainEl.scrollTop, extra);
  }

  contentHeight() {
    const tops = prefs.zoom === "whole" ? this.wholeLayout() : this.layout();
    return tops.content;
  }

  // The page's own tables (an assembly's reads, say), one tab each after the
  // viewer's. A row naming one of the reads (its file) is linked to it.
  renderPageTables() {
    for (const table of this.pageTables) {
      table.button.remove();
      table.panel.remove();
    }
    this.pageTables = [];
    const tables =
      this.panes && Array.isArray(this.data.tables) ? this.data.tables : [];
    const rowOf = new Map(this.rows.map((row, index) => [row.source, index]));
    const spacer = this.tabStrip.querySelector(".abi-tv-spacer");
    for (const table of tables) {
      if (!table || !table.id || !Array.isArray(table.rows)) continue;
      const tab = `table:${table.id}`;
      const button = el("button", "abi-tv-tab");
      button.type = "button";
      button.setAttribute("role", "tab");
      button.dataset.tab = tab;
      this.tabStrip.insertBefore(button, spacer);
      const panel = el("div", "abi-tv-panel");
      panel.dataset.panel = tab;
      panel.setAttribute("role", "tabpanel");
      const columns = Array.isArray(table.columns) ? table.columns : [];
      const head = el("tr");
      for (const column of columns)
        head.appendChild(
          el("th", column.numeric ? "abi-av-num" : "", column.label || ""),
        );
      const body = table.rows.map((row) => {
        const tr = el("tr", row.muted ? "abi-av-muted" : "");
        const index = rowOf.get(row.source);
        if (index !== undefined) {
          tr.dataset.row = String(index);
          tr.tabIndex = 0;
          tr.title = "Click to pick this read";
        }
        (row.cells || []).forEach((cell, at) =>
          tr.appendChild(
            el(
              "td",
              columns[at]?.numeric ? "abi-av-num" : "",
              cell === null || cell === undefined || cell === ""
                ? "—"
                : String(cell),
            ),
          ),
        );
        return tr;
      });
      const thead = el("thead");
      thead.appendChild(head);
      const tbody = el("tbody");
      tbody.append(...body);
      const element = el("table", "abi-av-table abi-av-page-table");
      element.append(thead, tbody);
      const wrap = el("div", "abi-av-tablewrap");
      wrap.appendChild(element);
      panel.appendChild(wrap);
      this.bottomEl.appendChild(panel);
      this.pageTables.push({
        tab,
        label: table.label || table.id,
        count: table.rows.length,
        button,
        panel,
        body: tbody,
      });
    }
    this.tabButtons = [...this.tabStrip.querySelectorAll(".abi-tv-tab")];
    this.panels = Object.fromEntries(
      [...this.bottomEl.querySelectorAll(".abi-tv-panel")].map((panel) => [
        panel.dataset.panel,
        panel,
      ]),
    );
  }

  availableTabs() {
    const tabs = [];
    if (this.proteinCount) tabs.push("proteins");
    tabs.push("disagreements");
    // Alleles by sample needs two samples and a site where they could differ.
    if (this.samples.length > 1 && !this.samplesEl.hidden) tabs.push("alleles");
    // Samples: a tree once there are three samples (or two and a reference),
    // or the way to one (see treeHint).
    if (this.tree || this.treeHint) tabs.push("tree");
    for (const table of this.pageTables) tabs.push(table.tab);
    return tabs;
  }

  applyTab() {
    if (!this.panes || !this.data) return;
    const tabs = this.availableTabs();
    const wanted = this.tabOverride ?? prefs.bottomTab;
    const tab = tabs.includes(wanted) ? wanted : tabs[0];
    const labels = {
      proteins: `Protein by sample · ${fmt(this.proteinCount)}`,
      disagreements: `Disagreements · ${fmt(this.disagreements.length)}`,
      alleles: "Alleles by sample",
      tree: `Samples · ${fmt(this.tree ? this.tree.tips.filter((tip) => tip.kind === "sample").length : this.samples.length)}`,
    };
    for (const table of this.pageTables)
      labels[table.tab] = `${table.label} · ${fmt(table.count)}`;
    for (const button of this.tabButtons) {
      const name = button.dataset.tab;
      button.hidden = !tabs.includes(name);
      button.textContent = labels[name];
      button.setAttribute("aria-selected", String(name === tab));
    }
    for (const [name, panel] of Object.entries(this.panels))
      panel.hidden = name !== tab;
    // The tree lines its tips up with the table's rows, which needs them shown.
    if (tab === "tree") requestAnimationFrame(() => this.drawTreeFigure());
  }

  showTab(tab) {
    this.tabOverride = null;
    prefs.bottomTab = tab;
    this.setBottomOpen(true);
    savePrefs();
    this.applyTab();
    this.layoutPanes();
    this.requestDraw();
  }

  toggleBottom() {
    this.setBottomOpen(!this.bottomIsOpen());
    savePrefs();
    this.layoutPanes();
    this.requestDraw();
  }

  // The main pane scrolled: the reads move under the fixed rows.
  onScroll() {
    const extra = Math.max(0, this.contentHeight() - this.viewHeight);
    const scrollY = Math.min(this.mainEl.scrollTop, extra);
    if (scrollY === this.scrollY) return;
    this.scrollY = scrollY;
    if (this.menuOpen) this.closeMenu();
    if (this.lastPointer)
      this.hoverAt(this.lastPointer.clientX, this.lastPointer.clientY);
    this.requestDraw();
  }

  // Back from the Sequence Viewer: select and centre the column a read was
  // opened at, once per request. The reference (or consensus) position wins
  // over the column, which may have moved if the alignment was recomputed.
  applyFocus(focus) {
    if (!focus || !this.data) return;
    const key = `${this.data.id}\u0000${focus.nonce}`;
    if (appliedFocus.has(key)) return;
    appliedFocus.add(key);
    let column = Number.isInteger(focus.position)
      ? this.positions.indexOf(focus.position)
      : -1;
    if (column < 0 && Number.isInteger(focus.column)) column = focus.column;
    if (column < 0 || column >= this.data.length) return;
    if (prefs.zoom === "whole") {
      prefs.zoom = "bases";
      savePrefs();
      this.applyZoom();
    }
    this.selectColumn(column);
    this.centreOn(column);
    // On a first mount the canvas may not have its width yet.
    requestAnimationFrame(() => this.centreOn(column));
  }

  load(data) {
    this.data = data;
    this.lowQuality = data.low_quality || LOW_QUALITY_DEFAULT;
    // An assembly's consensus quality per column (255: none).
    this.consensusQual = data.consensus_quals
      ? decodeBytes(data.consensus_quals)
      : null;
    this.palette = this.resolvePalette();
    this.textOnCache = new Map();
    this.rows = data.rows.map((row) => this.prepareRow(row));
    // Reads from one sample often share a name: label those by file instead.
    const nameCounts = new Map();
    for (const row of this.rows)
      nameCounts.set(row.name, (nameCounts.get(row.name) || 0) + 1);
    // The page's short names, "Sample-12 · 27-F", where it gives them.
    const shortNames = data.read_names || {};
    for (const row of this.rows) {
      row.shortName = shortNames[row.source] || null;
      row.label =
        row.shortName || (nameCounts.get(row.name) > 1 ? row.source : row.name);
    }
    this.reference = data.reference ? data.reference.bases : null;
    this.positions = this.computePositions();
    this.features = (data.features || []).map((feature) => ({
      ...feature,
      textColour: this.readableOn(feature.colour),
    }));
    this.laneCount = this.features.length
      ? Math.max(...this.features.map((feature) => feature.lane)) + 1
      : 0;
    this.codingLanes = [
      ...new Set(
        this.features
          .filter((feature) => feature.codons.length)
          .map((feature) => feature.lane),
      ),
    ].sort((a, b) => a - b);
    // Every disagreement; those stepped through are this.disagreements.
    this.allDisagreements = data.disagreements || [];
    // Judged alignments and assemblies: the quality the reads against must
    // add up to for a disagreement to be worth a look.
    this.judged = Number.isInteger(data.judged) ? data.judged : null;
    this.canStep = this.judged !== null && this.allDisagreements.length > 0;
    this.filterDisagreements();
    // An assembly's kept consensus, [first, last] columns, once its ends are
    // trimmed; disagreements in the trimmed ends are only counted.
    this.kept = Array.isArray(data.kept) ? data.kept : null;
    this.trimmedDisagreements = data.trimmed_disagreements || 0;
    const featureById = new Map(this.features.map((f) => [f.id, f]));
    this.frameFeatures = ((data.frames && data.frames.features) || [])
      .map((entry) => ({ ...entry, feature: featureById.get(entry.feature) }))
      .filter((entry) => entry.feature);
    this.frameLanes = [
      ...new Set(this.frameFeatures.map((entry) => entry.feature.lane)),
    ].sort((a, b) => a - b);
    this.readFrames = this.frameFeatures.filter(
      (entry) => entry.mode === "reads",
    );
    this.proteins = data.proteins || [];
    // Reads that share a sample name are one sample (see group_rows_by_sample).
    this.samples = data.samples || [];
    this.sites = data.sites || [];
    this.sampleOfRow = this.rows.map(() => 0);
    this.samples.forEach((sample, index) => {
      for (const row of sample.rows) this.sampleOfRow[row] = index;
    });
    // Removing a read: {label, min_reads}, when the page offers it.
    this.removeInfo = data.remove || null;
    this.rowFilter = rowFilters.get(data.id) || null;
    this.applyHidden();
    this.filterDisagreements();
    this.sampleProteins = data.sample_proteins || [];
    // Samples: one tip per sample, compared where both are read (sample_tree).
    const before = this.tree;
    this.tree =
      data.tree && Array.isArray(data.tree.tips) && data.tree.tips.length >= 3
        ? data.tree
        : null;
    // Too few samples for a tree, though each read on its own would make one
    // (every read one sample, say): the Samples tab still shows, to offer
    // Each read.
    const grouping = data.grouping;
    this.treeHint = Boolean(
      !this.tree &&
      data.grouping_switch &&
      grouping &&
      grouping.by === "name" &&
      grouping.read_tips >= 3,
    );
    if (this.treeId !== data.id) {
      this.treeId = data.id;
      // An assembly whose reads agree has nothing to list: its table starts
      // closed, and the traces get the room.
      this.paneOverride =
        !this.reference &&
        !data.row_noun &&
        !data.open_tab &&
        this.rows.length === 2 &&
        !this.allDisagreements.length
          ? false
          : null;
      this.treePick = null;
      this.tabOverride = data.open_tab || null;
    } else if (this.treePick) {
      // The same alignment, its tips perhaps changed: keep what was picked
      // by name, or nothing.
      const named = (tip) => {
        const name = before && before.tips[tip] ? before.tips[tip].name : null;
        const found = this.tree
          ? this.tree.tips.findIndex((item) => item.name === name)
          : -1;
        return found >= 0 ? found : null;
      };
      const tips = this.treePick.pair || [this.treePick.tip];
      const now = tips.map(named);
      this.treePick = now.some((tip) => tip === null)
        ? null
        : this.treePick.pair
          ? { pair: now }
          : { tip: now[0] };
    }
    this.sampleFrames = (data.sample_frames || [])
      .map((entry) => ({ ...entry, feature: featureById.get(entry.feature) }))
      .filter((entry) => entry.feature);
    this.coverage = this.computeCoverage();
    this.root.classList.toggle("abi-av-no-coding", !this.codingLanes.length);
    this.root.classList.toggle("abi-av-no-reference", !this.reference);

    const saved = viewStates.get(data.id);
    const centreColumn =
      saved && saved.centrePosition != null
        ? this.positions.indexOf(saved.centrePosition)
        : -1;
    if (saved && saved.signature === this.signature) {
      this.offset = saved.offset;
      this.selected = saved.selected;
      this.current = saved.current;
    } else if (centreColumn >= 0) {
      // The same alignment, recomputed: stay where the user was.
      const selected =
        saved.selectedPosition == null
          ? -1
          : this.positions.indexOf(saved.selectedPosition);
      this.selected = selected >= 0 ? selected : null;
      this.current = this.disagreements.findIndex(
        (entry) =>
          this.selected !== null &&
          entry.start <= this.selected &&
          entry.end >= this.selected,
      );
      this.centreOn(centreColumn);
    } else if (this.disagreements.length) {
      this.current = 0;
      this.selected = null;
      this.centreOn(this.disagreements[0].start);
    } else {
      this.current = -1;
      this.selected = null;
      this.offset = data.covered ? data.covered[0] : 0;
    }
    // The reads keep the order they had, by where its disagreement is.
    this.orderItem = saved
      ? (this.allDisagreements.find(
          (entry) =>
            saved.ordered != null &&
            (this.positions[entry.start] ??
              this.neighbourPosition(entry.start, -1)) === saved.ordered,
        ) ?? null)
      : (this.disagreements[this.current] ?? null);
    const pickedSource = saved?.selectedSource ?? null;
    const picked =
      pickedSource === null
        ? -1
        : this.rows.findIndex((row) => row.source === pickedSource);
    this.selectedRow = picked >= 0 && this.isShown(picked) ? picked : null;
    this.hoverRow = null;
    this.hoverSample = null;
    this.closeMenu();
    this.renderTable();
    this.renderMatrix();
    this.renderProteins();
    this.renderTree();
    this.renderGrouping();
    this.renderPageTables();
    this.applyTab();
    this.applyZoom();
    this.updateStatus();
    this.requestDraw();
  }

  prepareRow(row) {
    const quals = decodeBytes(row.quals);
    let trace = null;
    if (row.trace) {
      trace = {
        first: row.trace.first,
        count: row.trace.count,
        samples: row.trace.samples,
        values: decodeBytes(row.trace.b64),
      };
    }
    // Query index of each column (-1 where the read has no base).
    let queryIndex;
    if (row.query && row.query.index) {
      const bytes = decodeBytes(row.query.index);
      queryIndex = new Int32Array(bytes.buffer, 0, bytes.length >> 2);
    } else {
      queryIndex = new Int32Array(row.bases.length).fill(-1);
      if (row.query) {
        let next = row.query.first;
        for (let column = 0; column < row.bases.length; column += 1) {
          const base = row.bases[column];
          if (base !== " " && base !== "-") queryIndex[column] = next++;
        }
      }
    }
    return { ...row, qual: quals, traceData: trace, queryIndex };
  }

  // 1-based reference positions (reference kinds) or consensus positions
  // (pairwise) for every column; null where the column has none.
  computePositions() {
    const data = this.data;
    const positions = new Array(data.length).fill(null);
    if (this.reference) {
      // A circular reference's positions run on past its end and round to 1.
      const circle = data.reference.circular || 0;
      let position = data.reference.start - 1;
      for (let column = 0; column < data.length; column += 1) {
        if (this.reference[column] !== "-") {
          position += 1;
          positions[column] = circle ? ((position - 1) % circle) + 1 : position;
        }
      }
    } else {
      // Consensus positions count the whole consensus, so a view cropped to
      // its kept part starts after the bases trimmed before it.
      let position = data.position_offset || 0;
      for (let column = 0; column < data.length; column += 1) {
        const base = data.consensus[column];
        if (base !== " " && base !== "-") {
          position += 1;
          positions[column] = position;
        }
      }
    }
    return positions;
  }

  computeCoverage() {
    const depth = new Uint16Array(this.data.length);
    for (const row of this.rows) {
      if (!row.span) continue;
      for (let column = row.span[0]; column <= row.span[1]; column += 1)
        if (row.bases[column] !== " ") depth[column] += 1;
    }
    return depth;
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
    const dark = parsed && parsed.a > 0 ? luminance(parsed) < 0.45 : false;
    const text = this.resolveColor(
      `var(--st-text-color, ${dark ? "#fafafa" : "#31333f"})`,
    );
    this.probe.style.fontFamily = "var(--st-code-font, monospace)";
    const codeFont = getComputedStyle(this.probe).fontFamily;
    this.probe.style.fontFamily = "";
    return this.makePalette({
      dark,
      background:
        parsed && parsed.a > 0 ? background : dark ? "#0e1117" : "#ffffff",
      text,
      font: getComputedStyle(this.root).fontFamily,
      codeFont,
    });
  }

  // The light theme's colours, for an export on white whatever the app shows.
  whitePalette() {
    return this.makePalette({
      dark: false,
      background: "#ffffff",
      text: "#31333f",
      font: this.palette.font,
      codeFont: this.palette.codeFont,
    });
  }

  makePalette({ dark, background, text, font, codeFont }) {
    const rgb = parseColor(text) || { r: 49, g: 51, b: 63 };
    const alpha = (a) => `rgba(${rgb.r}, ${rgb.g}, ${rgb.b}, ${a})`;
    return {
      dark,
      background,
      text,
      muted: alpha(0.55),
      soft: alpha(0.35),
      faint: alpha(0.1),
      // The shadow where reads scroll under the fixed rows.
      edgeShade: dark ? "rgba(0, 0, 0, 0.45)" : "rgba(0, 0, 0, 0.1)",
      band: alpha(0.07),
      bandEdge: alpha(0.3),
      trace: dark ? DARK_TRACE : LIGHT_TRACE,
      good: dark ? "#22c55e" : "#16a34a",
      goodSoft: dark ? "rgba(34, 197, 94, 0.24)" : "rgba(22, 163, 74, 0.18)",
      goodSofter: dark ? "rgba(34, 197, 94, 0.14)" : "rgba(22, 163, 74, 0.1)",
      part: "#eab308",
      low: "#ef4444",
      cover2: dark ? "rgba(34, 197, 94, 0.45)" : "rgba(22, 163, 74, 0.4)",
      cover1: dark ? "rgba(234, 179, 8, 0.45)" : "rgba(202, 138, 4, 0.4)",
      weak: dark ? "rgba(234, 179, 8, 0.24)" : "rgba(202, 138, 4, 0.18)",
      trimmed: dark ? "rgba(14, 17, 23, 0.62)" : "rgba(255, 255, 255, 0.64)",
      keptEdge: dark ? "#fbbf24" : "#d97706",
      // Which read you're on.
      accent: dark ? "#60a5fa" : "#2563eb",
      accentSoft: dark ? "rgba(96, 165, 250, 0.45)" : "rgba(37, 99, 235, 0.4)",
      pickedBand: dark
        ? "rgba(96, 165, 250, 0.11)"
        : "rgba(37, 99, 235, 0.085)",
      pickedHover: dark
        ? "rgba(96, 165, 250, 0.15)"
        : "rgba(37, 99, 235, 0.12)",
      hoverBand: alpha(dark ? 0.05 : 0.045),
      mateBand: alpha(0.022),
      hoverBar: alpha(0.32),
      font,
      codeFont,
    };
  }

  // Dark or light text, whichever reads better on a fill colour (cached).
  textOn(colour) {
    this.textOnCache ||= new Map();
    if (!this.textOnCache.has(colour))
      this.textOnCache.set(colour, this.readableOn(colour));
    return this.textOnCache.get(colour);
  }

  readableOn(colour) {
    this.probe.style.color = "";
    this.probe.style.color = colour;
    const parsed = parseColor(getComputedStyle(this.probe).color);
    return parsed && luminance(parsed) > 0.5 ? "#1a1a1a" : "#ffffff";
  }

  // ---- layout -----------------------------------------------------------

  colWidth() {
    return prefs.col;
  }

  visibleColumns() {
    const width = this.canvas.clientWidth || 800;
    return Math.max(1, (width - GUTTER) / this.colWidth());
  }

  clampOffset() {
    const max = Math.max(0, this.data.length - this.visibleColumns() + 2);
    this.offset = clamp(this.offset, -1, max);
  }

  centreOn(column) {
    this.offset = column - this.visibleColumns() / 2 + 0.5;
    this.clampOffset();
    this.requestDraw();
  }

  // The reads as they are drawn: in their own order, or, while stepping
  // through disagreements, the ones that differ there first. With few reads,
  // or when all or none of the shown ones differ, nothing moves.
  rowOrder() {
    const natural = this.rows.map((_row, index) => index);
    const item = this.orderItem;
    if (!item || prefs.zoom === "whole") return { order: natural, first: 0 };
    const differs = new Set(item.rows);
    const shown = natural.filter((index) => this.isShown(index));
    const first = shown.filter((index) => differs.has(index));
    if (shown.length < 3 || !first.length || first.length === shown.length)
      return { order: natural, first: 0 };
    return {
      order: [
        ...first,
        ...natural.filter(
          (index) => !(this.isShown(index) && differs.has(index)),
        ),
      ],
      first: first.length,
    };
  }

  // Put the reads that differ at the disagreement stepped to first.
  orderFor(item) {
    if (this.orderItem === item) return;
    const before = this.rowOrder().order.join();
    this.orderItem = item;
    if (!this.panes || this.rowOrder().order.join() === before) return;
    this.mainEl.scrollTop = 0;
    this.scrollY = 0;
  }

  // A read's difference where the reads are ordered by it: "T missing at 650".
  differenceText(row) {
    const { start, end } = this.orderItem;
    const against = (this.reference || this.data.consensus)
      .slice(start, end + 1)
      .replaceAll("-", "")
      .trim();
    const bases = row.bases
      .slice(start, end + 1)
      .replaceAll("-", "")
      .trim();
    const change = !bases
      ? `${against} missing`
      : !against
        ? `${bases} added`
        : `${against} → ${bases}`;
    const where = this.positionText(start, end).replace("consensus ", "");
    return where.startsWith("between")
      ? `${change} ${where}`
      : `${change} at ${where}`;
  }

  // The traces' height: taller when the bottom pane is closed and the reads
  // leave room to spare.
  traceHeight() {
    if (!this.panes || !this.viewHeight || this.bottomIsOpen())
      return ROW.trace;
    const shown = this.shownCount();
    if (!shown) return ROW.trace;
    const spare = this.viewHeight - this.layout(ROW.trace).content;
    return clamp(
      Math.floor(ROW.trace + spare / shown),
      ROW.trace,
      MAX_TRACE_HEIGHT,
    );
  }

  layout(trace = this.traceHeight()) {
    const tops = { trace };
    let y = ROW.pad;
    tops.ruler = y;
    y += ROW.ruler;
    tops.features = y;
    y += this.laneCount * ROW.lane + (this.laneCount ? 4 : 0);
    tops.translation = y;
    const translationLanes =
      prefs.translation && this.codingLanes.length ? this.codingLanes : [];
    y += translationLanes.length * ROW.lane + (translationLanes.length ? 4 : 0);
    tops.translationLanes = translationLanes;
    tops.frames = y;
    tops.frameLanes = prefs.translation ? this.frameLanes : [];
    y += tops.frameLanes.length * ROW.lane + (tops.frameLanes.length ? 4 : 0);
    tops.strip = this.rowStrips() ? ROW.lane : 0;
    tops.reference = this.reference ? y : null;
    if (this.reference) y += ROW.reference;
    tops.consensus = y;
    y += ROW.consensus;
    tops.identity = y;
    y += ROW.identity + 4;
    // The reads start here. With panes they scroll under the rows above, so
    // their tops (and tops.end, where the last one ends) are where they are
    // drawn: scrollY higher up than in the whole canvas.
    tops.rowsTop = y;
    const shift = this.panes ? this.scrollY : 0;
    const { order, first } = this.rowOrder();
    tops.order = order;
    // By read, wherever it is drawn: its top, and where the next thing starts.
    tops.rows = [];
    tops.ends = [];
    // The headings over the reads that differ and over the rest.
    tops.headings = [];
    const heading = (kind, count) => {
      tops.headings.push({ kind, count, top: y - shift });
      y += ROW.heading;
    };
    order.forEach((index, place) => {
      if (first && place === 0) heading("differ", first);
      if (first && place === first) heading("match", this.shownCount() - first);
      tops.rows[index] = y - shift;
      if (!this.hiddenRows.has(index))
        y +=
          ROW.gap + tops.strip + (this.showTraceFor() ? trace : 0) + ROW.bases;
      tops.ends[index] = y - shift;
    });
    tops.last = order.findLast((index) => this.isShown(index));
    tops.end = y - shift;
    tops.content = y + ROW.pad;
    tops.height =
      this.panes && this.viewHeight ? this.viewHeight : tops.content;
    return tops;
  }

  showTraceFor() {
    return prefs.traces && this.rows.some((row) => row.traceData);
  }

  // Reads get frame strips when they make different proteins (and the
  // translation is shown).
  // A row of amino acids above each read: its sample's protein when "Each
  // sample's protein" is on, else (as before) only where reads differ in frame.
  rowStrips() {
    if (!prefs.translation) return false;
    if (prefs.sampleProtein && this.sampleFrames.length) return true;
    return this.readFrames.length > 0;
  }

  // The disagreement the status bar describes: the selected column's, or the
  // current one.
  activeItem() {
    if (this.selected !== null)
      return (
        this.disagreements.find(
          (entry) => entry.start <= this.selected && entry.end >= this.selected,
        ) || null
      );
    return this.disagreements[this.current] || null;
  }

  wholeLayout() {
    const tops = {};
    let y = WHOLE.pad;
    tops.ruler = y;
    y += WHOLE.ruler;
    tops.features = y;
    y += this.laneCount * WHOLE.lane + (this.laneCount ? 6 : 0);
    tops.coverage = y;
    y += WHOLE.coverage + 6;
    tops.consensus = y;
    y += WHOLE.consensus + 6;
    tops.rowsTop = y;
    const shift = this.panes ? this.scrollY : 0;
    tops.rows = this.rows.map((_row, index) => {
      const top = y - shift;
      if (!this.hiddenRows.has(index)) y += WHOLE.read;
      return top;
    });
    tops.ends = tops.rows.map((top, index) =>
      this.hiddenRows.has(index) ? top : top + WHOLE.read,
    );
    tops.last = tops.rows.findLastIndex((_top, index) => this.isShown(index));
    tops.end = y - shift;
    tops.content = y + WHOLE.pad;
    tops.height =
      this.panes && this.viewHeight ? this.viewHeight : tops.content;
    return tops;
  }

  applyZoom() {
    const whole = prefs.zoom === "whole";
    for (const button of this.zoomBtns)
      button.setAttribute(
        "aria-pressed",
        String((button.dataset.zoom === "whole") === whole),
      );
    this.overview.hidden = whole;
    this.narrowerBtn.disabled = whole || prefs.col <= MIN_COL;
    this.widerBtn.disabled = whole || prefs.col >= MAX_COL;
    if (this.panes) this.fitToWindow();
    else this.sizeCanvas();
  }

  // ---- drawing ------------------------------------------------------------

  requestDraw() {
    if (this.frame) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = 0;
      if (!this.data) return;
      if (prefs.zoom === "whole") this.drawWhole();
      else {
        this.draw();
        this.drawOverview();
      }
      this.markMatrixRows();
      this.updateCounter();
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
    ctx.clearRect(0, 0, width, height);
    return { width, height };
  }

  x(column) {
    return GUTTER + (column - this.offset) * this.colWidth();
  }

  draw() {
    const ctx = this.ctx;
    const size = this.prepareCanvas(this.canvas, ctx);
    if (!size) return;
    this.clampOffset();
    this.paintBases(ctx, size.width);
  }

  // The bases view, from this.offset, into width (the gutter included).
  // For an export, range [first, last] names the columns, so none spill, and
  // gutter false leaves the read names out (with edge px kept left of the
  // first column for its position number).
  paintBases(ctx, width, range = null, { gutter = true, edge = 0 } = {}) {
    const p = this.palette;
    const cw = this.colWidth();
    const tops = this.layout();
    const first = range ? range[0] : Math.max(0, Math.floor(this.offset));
    const last = range
      ? range[1]
      : Math.min(
          this.data.length - 1,
          Math.ceil(this.offset + (width - GUTTER) / cw),
        );
    const letters = cw >= LETTER_MIN_COL;
    const codeSize = Math.min(13, Math.max(9, cw + 1));

    ctx.save();
    ctx.beginPath();
    ctx.rect(GUTTER - edge, 0, width - GUTTER + edge, tops.height);
    ctx.clip();

    this.clipRows(ctx, tops, GUTTER, width, () =>
      this.drawLaneBands(ctx, tops, GUTTER, width, false),
    );

    // Current disagreement and selected column bands.
    const current = this.disagreements[this.current];
    if (current) {
      ctx.fillStyle = p.band;
      ctx.fillRect(
        this.x(current.start),
        0,
        (current.end - current.start + 1) * cw,
        tops.height,
      );
    }
    if (this.selected !== null) {
      const sx = this.x(this.selected);
      ctx.fillStyle = p.band;
      ctx.fillRect(sx, 0, cw, tops.height);
      ctx.strokeStyle = p.bandEdge;
      ctx.lineWidth = 1;
      ctx.strokeRect(sx + 0.5, 0.5, cw - 1, tops.height - 1);
    }

    this.drawRuler(ctx, tops.ruler, first, last);
    if (this.laneCount) this.drawFeatures(ctx, tops.features, first, last);
    for (const [index, lane] of tops.translationLanes.entries())
      this.drawTranslation(
        ctx,
        tops.translation + index * ROW.lane,
        lane,
        first,
        last,
      );
    for (const [index, lane] of tops.frameLanes.entries())
      this.drawFrameLane(
        ctx,
        tops.frames + index * ROW.lane,
        lane,
        first,
        last,
      );

    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.font = `${codeSize}px ${p.codeFont}`;
    if (tops.reference !== null) {
      for (let column = first; column <= last; column += 1) {
        const base = this.reference[column];
        if (!letters) continue;
        ctx.fillStyle = base === "-" ? p.soft : p.muted;
        ctx.fillText(
          base === "-" ? "–" : base,
          this.x(column) + cw / 2,
          tops.reference + ROW.reference / 2,
        );
      }
      this.drawRun(ctx, tops.reference + ROW.reference - 2, first, last);
    }

    // Consensus, filled where it differs from the reference.
    ctx.font = `600 ${codeSize}px ${p.codeFont}`;
    for (let column = first; column <= last; column += 1) {
      const base = this.data.consensus[column];
      if (base === " ") continue;
      const cx = this.x(column);
      const differs = this.reference && base !== this.reference[column];
      const fill =
        base === "-"
          ? "rgba(239, 68, 68, 0.35)"
          : p.trace[base] || INSERT_COLOUR;
      if (differs) {
        ctx.fillStyle = fill;
        ctx.fillRect(cx + 0.5, tops.consensus + 1, cw - 1, ROW.consensus - 2);
      } else if (base !== "-" && this.consensusWeak(column)) {
        // An assembly's consensus base below the quality threshold.
        ctx.fillStyle = p.weak;
        ctx.fillRect(cx + 0.5, tops.consensus + 1, cw - 1, ROW.consensus - 2);
      }
      if (letters) {
        ctx.fillStyle = differs && base !== "-" ? this.textOn(fill) : p.text;
        ctx.fillText(
          base === "-" ? "–" : base,
          cx + cw / 2,
          tops.consensus + ROW.consensus / 2 + 0.5,
        );
      }
    }
    const identityColour = { f: p.good, p: p.part, l: p.low };
    for (let column = first; column <= last; column += 1) {
      const colour = identityColour[this.data.identity[column]];
      if (!colour) continue;
      ctx.fillStyle = colour;
      ctx.fillRect(this.x(column), tops.identity, cw + 0.5, ROW.identity - 1);
    }

    const traceOn = this.showTraceFor();
    ctx.save();
    this.clipToRows(ctx, tops, GUTTER, width);
    this.rows.forEach((row, index) => {
      if (this.hiddenRows.has(index) || !this.rowInView(tops, index)) return;
      let top = tops.rows[index] + ROW.gap;
      if (tops.strip) {
        if (prefs.sampleProtein && this.sampleFrames.length)
          for (const entry of this.sampleFrames)
            this.drawFrameCodons(
              ctx,
              entry.samples[this.sampleOfRow[index]],
              top,
              ROW.lane,
              first,
              last,
              true,
            );
        else
          for (const entry of this.readFrames)
            this.drawFrameCodons(
              ctx,
              entry.rows[index],
              top,
              ROW.lane,
              first,
              last,
            );
        top += tops.strip;
      }
      if (traceOn) this.drawTrace(ctx, row, top, first, last, tops.trace);
      this.drawBases(
        ctx,
        row,
        top + (traceOn ? tops.trace : 0),
        first,
        last,
        codeSize,
      );
      if (gutter)
        this.drawOutOfView(ctx, row, tops.rows[index], tops.ends[index], width);
    });
    ctx.restore();
    this.drawTrimmedEnds(ctx, tops.consensus, tops.height, first, last);
    this.clipRows(ctx, tops, GUTTER, width, () => this.drawCrossing(ctx, tops));
    ctx.restore();

    if (gutter) this.drawGutter(ctx, tops);
    this.drawHeadings(ctx, tops, width);
    this.drawRowsEdge(ctx, tops, width);
  }

  // A read with no base in view: which way it is, and where it starts or ends.
  drawOutOfView(ctx, row, top, bottom, width) {
    if (!this.panes || !row.span) return;
    const [first, last] = row.span;
    const right = this.x(first) > width;
    const left = this.x(last + 1) < GUTTER;
    if (!right && !left) return;
    const p = this.palette;
    const at = this.positionText(
      right ? first : last,
      right ? first : last,
    ).replace("consensus ", "");
    ctx.font = `12px ${p.font}`;
    ctx.fillStyle = p.muted;
    ctx.textBaseline = "middle";
    ctx.textAlign = right ? "right" : "left";
    ctx.fillText(
      right ? `Starts at ${at} →` : `← Ends at ${at}`,
      right ? width - 12 : GUTTER + 12,
      (top + bottom + ROW.gap) / 2,
    );
  }

  // "Differs at 650 · 1 read" and "No difference there · 9 reads", over their reads.
  drawHeadings(ctx, tops, width) {
    if (!tops.headings.length) return;
    const p = this.palette;
    const { start, end } = this.orderItem;
    const where = this.positionText(start, end).replace("consensus ", "");
    this.clipRows(ctx, tops, 0, width, () => {
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      for (const { kind, count, top } of tops.headings) {
        ctx.fillStyle = p.background;
        ctx.fillRect(0, top, width, ROW.heading);
        ctx.fillStyle = p.hoverBand;
        ctx.fillRect(0, top, width, ROW.heading);
        ctx.font = `600 12px ${p.font}`;
        ctx.fillStyle = p.text;
        const title =
          kind === "differ"
            ? where.startsWith("between")
              ? `Differs ${where}`
              : `Differs at ${where}`
            : "No difference there";
        ctx.fillText(
          `${title} · ${fmt(count)} ${this.rowNoun(count)}`,
          12,
          top + ROW.heading / 2,
        );
      }
    });
  }

  // ---- panes: reads under the fixed rows --------------------------------------

  // Clip to where the reads are drawn: below the rows that stay put.
  clipToRows(ctx, tops, x0, x1) {
    ctx.beginPath();
    ctx.rect(
      x0,
      tops.rowsTop,
      x1 - x0,
      Math.max(0, tops.height - tops.rowsTop),
    );
    ctx.clip();
  }

  clipRows(ctx, tops, x0, x1, paint) {
    ctx.save();
    this.clipToRows(ctx, tops, x0, x1);
    paint();
    ctx.restore();
  }

  // Whether any of a read's lane is in view (bases view).
  rowInView(tops, index) {
    const top = tops.rows[index];
    const bottom = this.nextTop(tops, index) ?? tops.end;
    return bottom >= tops.rowsTop && top <= tops.height;
  }

  // Reads scrolled under the fixed rows: a line where they go under.
  drawRowsEdge(ctx, tops, width) {
    if (!this.panes || this.scrollY <= 0) return;
    const p = this.palette;
    ctx.fillStyle = p.faint;
    ctx.fillRect(0, tops.rowsTop - 1, width, 1);
    const shade = ctx.createLinearGradient(
      0,
      tops.rowsTop,
      0,
      tops.rowsTop + 6,
    );
    shade.addColorStop(0, p.edgeShade);
    shade.addColorStop(1, "rgba(0, 0, 0, 0)");
    ctx.fillStyle = shade;
    ctx.fillRect(0, tops.rowsTop, width, 6);
  }

  // ---- which read you're on ------------------------------------------------

  // "picked", "hover", "mate" (another read of the picked or pointed-at
  // read's sample, when there are several samples) or null.
  laneRole(index) {
    if (!this.isShown(index)) return null;
    if (index === this.selectedRow) return "picked";
    if (
      index === this.hoverRow ||
      (this.hoverSample !== null &&
        this.sampleOfRow[index] === this.hoverSample) ||
      (this.hoverSamples !== null &&
        this.hoverSamples.has(this.sampleOfRow[index]))
    )
      return "hover";
    if (this.samples.length > 1)
      for (const other of [this.selectedRow, this.hoverRow])
        if (
          other !== null &&
          other !== index &&
          this.sampleOfRow[other] === this.sampleOfRow[index]
        )
          return "mate";
    return null;
  }

  // A read's lane, top to bottom, half of each gap included so lanes meet.
  laneBox(tops, index, whole) {
    const top = tops.rows[index];
    if (whole) return [top, top + WHOLE.read];
    const next = this.nextTop(tops, index) ?? tops.end;
    return [top + ROW.gap / 2, next + ROW.gap / 2];
  }

  laneFill(role, index) {
    const p = this.palette;
    if (role === "picked")
      return index === this.hoverRow ? p.pickedHover : p.pickedBand;
    if (role === "hover") return p.hoverBand;
    if (role === "mate") return p.mateBand;
    return null;
  }

  drawLaneBands(ctx, tops, x0, x1, whole) {
    this.rows.forEach((_row, index) => {
      const fill = this.laneFill(this.laneRole(index), index);
      if (!fill) return;
      const [top, bottom] = this.laneBox(tops, index, whole);
      ctx.fillStyle = fill;
      ctx.fillRect(x0, top, x1 - x0, bottom - top);
    });
  }

  // The gutter's side of a lane: the same tint, a bar at the edge, and ⋯ for
  // the read's menu on the one pointed at or picked.
  drawLaneGutter(ctx, tops, whole) {
    const p = this.palette;
    this.rows.forEach((_row, index) => {
      const role = this.laneRole(index);
      if (!role) return;
      const [top, bottom] = this.laneBox(tops, index, whole);
      const fill = this.laneFill(role, index);
      ctx.fillStyle = fill;
      ctx.fillRect(0, top, GUTTER - 1, bottom - top);
      ctx.fillStyle =
        role === "picked"
          ? p.accent
          : role === "hover"
            ? p.hoverBar
            : p.accentSoft;
      ctx.fillRect(0, top, 3, bottom - top);
      if ((role === "picked" || index === this.hoverRow) && this.setTrigger) {
        ctx.font = `700 14px ${p.font}`;
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillStyle = p.muted;
        ctx.fillText("⋯", GUTTER - MENU_DOTS / 2, (top + bottom) / 2);
        ctx.textAlign = "left";
      }
    });
  }

  // The picked read's base in the picked column, outlined.
  drawCrossing(ctx, tops) {
    const index = this.selectedRow;
    const column = this.selected;
    if (index === null || column === null || !this.isShown(index)) return;
    if (this.rows[index].bases[column] === " ") return;
    const top =
      tops.rows[index] +
      ROW.gap +
      tops.strip +
      (this.showTraceFor() ? tops.trace : 0);
    const cw = this.colWidth();
    ctx.strokeStyle = this.palette.accent;
    ctx.lineWidth = 2;
    ctx.strokeRect(this.x(column) + 1, top + 1, cw - 2, ROW.bases - 2);
    ctx.lineWidth = 1;
  }

  // The shown read under a point on the canvas (its lane, or its name).
  rowAtY(clientY) {
    const box = this.canvas.getBoundingClientRect();
    const y = clientY - box.top;
    const whole = prefs.zoom === "whole";
    const tops = whole ? this.wholeLayout() : this.layout();
    if (y < tops.rowsTop) return null;
    const index = tops.rows.findIndex(
      (top, i) =>
        this.isShown(i) &&
        y >= top &&
        y <
          (whole
            ? top + WHOLE.read
            : (this.nextTop(tops, i) ?? tops.end + ROW.pad)),
    );
    return index >= 0 ? index : null;
  }

  hoverAt(clientX, clientY) {
    const row = this.rowAtY(clientY);
    const box = this.canvas.getBoundingClientRect();
    // A read's name is a button: it picks the read (its ⋯ opens the menu).
    this.canvas.style.cursor =
      row !== null && clientX - box.left < GUTTER ? "pointer" : "";
    // The whole file name on hover, where the short one is shown.
    const title =
      row !== null && clientX - box.left < GUTTER && this.rows[row].shortName
        ? this.rows[row].source
        : "";
    if (this.canvas.title !== title) this.canvas.title = title;
    if (row === this.hoverRow) return;
    this.hoverRow = row;
    this.requestDraw();
  }

  selectRow(index, reveal = false) {
    this.selectedRow = index !== null && this.isShown(index) ? index : null;
    this.updateStatus();
    this.requestDraw();
    if (reveal && this.selectedRow !== null) this.revealRow(this.selectedRow);
  }

  // Up and down: the previous or next shown read.
  stepRow(direction) {
    const shown = this.rowOrder().order.filter((index) => this.isShown(index));
    if (!shown.length) return;
    const at = shown.indexOf(this.selectedRow);
    const next =
      at < 0
        ? shown[direction > 0 ? 0 : shown.length - 1]
        : shown[clamp(at + direction, 0, shown.length - 1)];
    this.selectRow(next, true);
  }

  // Scroll the page just enough to show a read's lane.
  revealRow(index) {
    const whole = prefs.zoom === "whole";
    const tops = whole ? this.wholeLayout() : this.layout();
    const [top, bottom] = this.laneBox(tops, index, whole);
    if (this.panes) {
      // Scroll the main pane, keeping the read below the fixed rows.
      const delta =
        top < tops.rowsTop
          ? tops.rows[index] - tops.rowsTop
          : bottom > tops.height
            ? Math.min(bottom - tops.height, top - tops.rowsTop)
            : 0;
      if (delta) {
        this.mainEl.scrollTop += delta;
        this.scrollY = this.mainEl.scrollTop;
        this.requestDraw();
      }
      return;
    }
    const box = this.canvas.getBoundingClientRect();
    let scroller = null;
    for (let node = this.root.parentElement; node; node = node.parentElement) {
      const overflow = getComputedStyle(node).overflowY;
      if (
        (overflow === "auto" || overflow === "scroll") &&
        node.scrollHeight > node.clientHeight
      ) {
        scroller = node;
        break;
      }
    }
    const view = scroller
      ? scroller.getBoundingClientRect()
      : { top: 0, bottom: window.innerHeight };
    // Room for Streamlit's header at the top.
    const y0 = box.top + top - (view.top + 64);
    const y1 = box.top + bottom - (view.bottom - 16);
    const delta = y0 < 0 ? y0 : y1 > 0 ? y1 : 0;
    if (delta) (scroller || window).scrollBy({ top: delta });
  }

  // Alleles by sample: the picked read's sample, and the pointed-at read's.
  markMatrixRows() {
    // The page's tables: the picked read's row, and the pointed-at one's.
    for (const table of this.pageTables)
      for (const tr of table.body.querySelectorAll("tr[data-row]")) {
        const index = Number(tr.dataset.row);
        tr.classList.toggle("abi-av-row-picked", index === this.selectedRow);
        tr.classList.toggle(
          "abi-av-row-pointed",
          index === this.hoverRow && index !== this.selectedRow,
        );
      }
    this.markTreeRows();
    if (!this.matrixBody || this.samplesEl.hidden) return;
    const picked =
      this.selectedRow === null ? null : this.sampleOfRow[this.selectedRow];
    const pointed =
      this.hoverRow === null ? null : this.sampleOfRow[this.hoverRow];
    for (const tr of this.matrixBody.querySelectorAll("tr[data-sample]")) {
      const sample = Number(tr.dataset.sample);
      tr.classList.toggle("abi-av-row-picked", sample === picked);
      tr.classList.toggle(
        "abi-av-row-pointed",
        sample === pointed && sample !== picked,
      );
    }
  }

  // "→ CL8_F: G (Q45) · sample CL8, with CL8_R", for the status line; with
  // no column, a nudge to pick one.
  pickedText(index, start, end) {
    const row = this.rows[index];
    const arrow = row.strand === "forward" ? "→" : "←";
    let head = `${arrow} ${row.label}`;
    if (start !== null) {
      // Outside the read, cellsText gives "–", which would read as a gap.
      let covers = false;
      for (let column = start; column <= end; column += 1)
        if (row.bases[column] !== " ") covers = true;
      const [cell] = this.cellsText(start, end, [index]);
      head += covers
        ? `: ${cell.bases.replaceAll("-", "–")}${cell.quality === null ? "" : ` (Q${cell.quality})`}`
        : ": no base here";
    }
    const parts = [head];
    if (this.samples.length > 1) {
      const sample = this.samples[this.sampleOfRow[index]];
      const mates = sample.rows
        .filter((other) => other !== index)
        .map((other) => this.rows[other].label);
      parts.push(
        `sample ${sample.name}${mates.length ? `, with ${mates.join(", ")}` : ""}`,
      );
    }
    if (start === null) parts.push("click one of its bases for the column");
    return parts.join(" · ");
  }

  // The picked read, if it is shown and (with a column) covers it.
  pickedCovering(column) {
    const index = this.selectedRow;
    if (index === null || !this.isShown(index)) return null;
    if (column !== null && this.rows[index].bases[column] === " ") return null;
    return index;
  }

  // Consensus ends trimmed off: greyed over the consensus and reads, with the
  // kept consensus's edges marked.
  drawTrimmedEnds(ctx, top, bottom, first, last) {
    if (!this.kept) return;
    const p = this.palette;
    const cw = this.colWidth();
    const [keepFrom, keepTo] = this.kept;
    ctx.fillStyle = p.trimmed;
    for (const [a, b] of [
      [first, Math.min(last, keepFrom - 1)],
      [Math.max(first, keepTo + 1), last],
    ])
      if (b >= a) ctx.fillRect(this.x(a), top, (b - a + 1) * cw, bottom - top);
    ctx.fillStyle = p.keptEdge;
    for (const edge of [keepFrom, keepTo + 1])
      if (edge >= first && edge <= last + 1)
        ctx.fillRect(this.x(edge) - 1, top, 2, bottom - top);
  }

  drawRuler(ctx, top, first, last) {
    const p = this.palette;
    const cw = this.colWidth();
    const step = niceStep(cw, 46);
    ctx.font = `10px ${p.font}`;
    ctx.textAlign = "center";
    ctx.textBaseline = "alphabetic";
    // A circular reference's origin is labelled wherever it falls, and a
    // label crowding it (5,400 just before 1) gives way.
    const origin = this.data.reference && this.data.reference.circular;
    const originColumn = origin ? this.positions.indexOf(1) : -1;
    for (let column = first; column <= last; column += 1) {
      const position = this.positions[column];
      if (position === null) continue;
      if (position % step !== 0 && !(origin && position === 1)) continue;
      if (
        originColumn >= 0 &&
        position !== 1 &&
        Math.abs(column - originColumn) * cw < 40
      )
        continue;
      const cx = this.x(column) + cw / 2;
      ctx.fillStyle = p.muted;
      ctx.fillText(fmt(position), cx, top + 10);
      ctx.fillRect(cx - 0.5, top + 12, 1, 4);
    }
  }

  drawFeatures(ctx, top, first, last) {
    const p = this.palette;
    ctx.textBaseline = "middle";
    for (const feature of this.features) {
      const y = top + feature.lane * ROW.lane + 1;
      const h = ROW.lane - 3;
      const parts = [...feature.parts].sort((a, b) => a[0] - b[0]);
      const tail = feature.strand === -1 ? parts[0] : parts[parts.length - 1];
      for (let k = 0; k < parts.length; k += 1) {
        const [a, b] = parts[k];
        if (b < first || a > last) continue;
        const x0 = this.x(a);
        const x1 = this.x(b + 1);
        ctx.fillStyle = feature.colour;
        ctx.beginPath();
        // A feature with no direction is a plain bar.
        const head =
          feature.strand !== 0 && parts[k] === tail && x1 - x0 > 14 ? 7 : 0;
        if (head && feature.strand === -1) {
          ctx.moveTo(x0 + head, y);
          ctx.lineTo(x1, y);
          ctx.lineTo(x1, y + h);
          ctx.lineTo(x0 + head, y + h);
          ctx.lineTo(x0, y + h / 2);
        } else {
          ctx.moveTo(x0, y);
          ctx.lineTo(x1 - head, y);
          ctx.lineTo(x1, y + h / 2);
          ctx.lineTo(x1 - head, y + h);
          ctx.lineTo(x0, y + h);
        }
        ctx.closePath();
        ctx.fill();
        // The name at the visible start of the bar, if it fits.
        const left = Math.max(x0, GUTTER) + 5;
        const room = x1 - head - left - 4;
        ctx.font = `600 11px ${p.font}`;
        if (room > 24) {
          ctx.save();
          ctx.beginPath();
          ctx.rect(left, y, room, h);
          ctx.clip();
          ctx.fillStyle = feature.textColour;
          ctx.textAlign = "left";
          ctx.fillText(feature.name, left, y + h / 2 + 0.5);
          ctx.restore();
        }
      }
      for (let k = 0; k + 1 < parts.length; k += 1) {
        const from = this.x(parts[k][1] + 1);
        const to = this.x(parts[k + 1][0]);
        if (to < GUTTER) continue;
        ctx.strokeStyle = feature.colour;
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        ctx.moveTo(from, y + h / 2);
        ctx.lineTo(to, y + h / 2);
        ctx.stroke();
      }
    }
    ctx.lineWidth = 1;
  }

  drawTranslation(ctx, top, lane, first, last) {
    const p = this.palette;
    const cw = this.colWidth();
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.font = `600 ${Math.min(12, Math.max(9, cw))}px ${p.codeFont}`;
    for (const feature of this.features) {
      if (feature.lane !== lane || !feature.codons.length) continue;
      for (const [a, b, middle, aa, changed, number] of feature.codons) {
        if (b < first || a > last) continue;
        const x0 = this.x(a);
        const x1 = this.x(b + 1);
        if (changed) ctx.fillStyle = "rgba(239, 68, 68, 0.45)";
        else {
          ctx.fillStyle = feature.colour;
          ctx.globalAlpha = number % 2 ? 0.32 : 0.16;
        }
        ctx.fillRect(x0 + 0.5, top + 1, x1 - x0 - 1, ROW.lane - 2);
        ctx.globalAlpha = 1;
        if (cw * 3 < 10) continue;
        const label = changed
          ? cw * 3 >= 30
            ? `${aa}→${changed}`
            : changed
          : aa;
        ctx.fillStyle = p.text;
        ctx.fillText(label, this.x(middle) + cw / 2, top + ROW.lane / 2 + 0.5);
      }
    }
  }

  // An indel inside a repeat could sit anywhere along it: bracket the stretch.
  drawRun(ctx, y, first, last) {
    const item = this.activeItem();
    if (!item || !item.run) return;
    const [a, b] = item.run.columns;
    if (b < first || a > last) return;
    const x0 = this.x(a) + 1.5;
    const x1 = this.x(b + 1) - 1.5;
    ctx.strokeStyle = FLAG_COLOUR;
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.moveTo(x0, y - 4);
    ctx.lineTo(x0, y);
    ctx.lineTo(x1, y);
    ctx.lineTo(x1, y - 4);
    ctx.stroke();
    ctx.lineWidth = 1;
  }

  // One frame lane: the consensus in its own frame, or (when the reads make
  // different proteins) a note that each read shows its own.
  drawFrameLane(ctx, top, lane, first, last) {
    const p = this.palette;
    for (const entry of this.frameFeatures) {
      if (entry.feature.lane !== lane) continue;
      if (entry.mode === "consensus") {
        this.drawFrameCodons(ctx, entry.consensus, top, ROW.lane, first, last);
        continue;
      }
      const a = Math.min(...entry.feature.parts.map((part) => part[0]));
      const b = Math.max(...entry.feature.parts.map((part) => part[1]));
      if (b < first || a > last) continue;
      const x0 = Math.max(this.x(a), GUTTER) + 0.5;
      const x1 = Math.min(this.x(b + 1), this.canvas.clientWidth) - 0.5;
      ctx.save();
      ctx.beginPath();
      ctx.rect(x0, top, x1 - x0, ROW.lane);
      ctx.clip();
      ctx.setLineDash([4, 3]);
      ctx.strokeStyle = p.dark
        ? "rgba(196, 181, 253, 0.7)"
        : "rgba(124, 58, 237, 0.6)";
      ctx.strokeRect(x0 + 0.5, top + 1.5, x1 - x0 - 1, ROW.lane - 3);
      ctx.setLineDash([]);
      ctx.font = `12px ${p.font}`;
      ctx.textAlign = "left";
      ctx.textBaseline = "middle";
      ctx.fillStyle = p.dark ? "#ddd6fe" : "#5b21b6";
      const text =
        entry.groups > 1
          ? `The reads make ${entry.groups} different ${entry.feature.name} proteins here, so each read shows its own frame below`
          : "Each read shows its own frame below";
      ctx.fillText(text, x0 + 8, top + ROW.lane / 2 + 0.5);
      ctx.restore();
    }
  }

  // Codons of one sequence in its own frame: a green line while it is in the
  // reference's frame, red where it is shifted or changed, the new stop, then
  // hatching to the end of the feature.
  // letters: in-frame codons get a faint box and their amino acid too (each
  // sample's protein), not just a line.
  drawFrameCodons(ctx, frame, top, height, first, last, letters = false) {
    if (!frame) return;
    const p = this.palette;
    const cw = this.colWidth();
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.font = `600 ${Math.min(12, Math.max(9, cw))}px ${p.codeFont}`;
    const y = top + height / 2 + 0.5;
    frame.codons.forEach(([a, b, state, aa], index) => {
      if (b < first || a > last) return;
      const x0 = this.x(a);
      const w = this.x(b + 1) - x0;
      const mid = x0 + w / 2;
      if (state === "i" && letters) {
        ctx.fillStyle = index % 2 ? p.goodSoft : p.goodSofter;
        ctx.fillRect(x0 + 0.5, top + 1, w - 1, height - 2);
        if (w >= 10) {
          ctx.fillStyle = p.text;
          ctx.fillText(aa, mid, y);
        }
        return;
      }
      if (state === "i") {
        ctx.fillStyle = p.good;
        ctx.fillRect(x0, top + height / 2 - 1, w, 2);
        return;
      }
      if (state === "s") {
        ctx.strokeStyle = "rgba(239, 68, 68, 0.85)";
        ctx.lineWidth = 1;
        ctx.strokeRect(x0 + 1, top + 1.5, w - 2, height - 3);
        if (w >= 10) {
          ctx.fillStyle = p.dark ? "#fca5a5" : "#b91c1c";
          ctx.fillText(aa, mid, y);
        }
        return;
      }
      if (state === "x") {
        ctx.fillStyle = STOP_COLOUR;
        ctx.fillRect(x0 + 0.5, top + 1, w - 1, height - 2);
        if (w >= 10) {
          ctx.fillStyle = "#ffffff";
          ctx.fillText(w >= 34 ? "Stop" : "*", mid, y);
        }
        return;
      }
      ctx.fillStyle =
        state === "u"
          ? p.soft
          : index % 2
            ? "rgba(239, 68, 68, 0.6)"
            : "rgba(239, 68, 68, 0.45)";
      ctx.fillRect(x0 + 0.5, top + 1, w - 1, height - 2);
      if (w >= 10) {
        ctx.fillStyle = p.dark ? "#ffffff" : "#1a1a1a";
        ctx.fillText(aa, mid, y);
      }
    });
    if (frame.after) {
      const [a, b] = frame.after;
      if (b >= first && a <= last) {
        const x0 = Math.max(this.x(a), GUTTER);
        const x1 = this.x(b + 1);
        this.hatch(ctx, this.x(a), x0, x1, top + 1, height - 2);
        if (x1 - x0 > 170) {
          ctx.font = `11px ${p.font}`;
          ctx.textAlign = "left";
          ctx.fillStyle = p.dark ? "#fecaca" : "#b91c1c";
          ctx.fillText("no protein after the stop", x0 + 6, y);
        }
      }
    }
  }

  // Red diagonal hatching between x0 and x1, anchored at origin so it does
  // not crawl while panning.
  hatch(ctx, origin, x0, x1, top, height) {
    if (x1 <= x0) return;
    ctx.save();
    ctx.beginPath();
    ctx.rect(x0, top, x1 - x0, height);
    ctx.clip();
    ctx.fillStyle = "rgba(239, 68, 68, 0.07)";
    ctx.fillRect(x0, top, x1 - x0, height);
    ctx.strokeStyle = "rgba(239, 68, 68, 0.5)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    let x = origin - height;
    if (x < x0 - height) x += Math.floor((x0 - height - x) / 6) * 6;
    for (; x < x1; x += 6) {
      ctx.moveTo(x, top + height);
      ctx.lineTo(x + height, top);
    }
    ctx.stroke();
    ctx.restore();
  }

  drawTrace(ctx, row, top, first, last, height) {
    const trace = row.traceData;
    if (!trace) return;
    const p = this.palette;
    const cw = this.colWidth();
    const h = height - 4;
    const { samples, values } = trace;
    const from = Math.max(first, trace.first);
    const to = Math.min(last, trace.first + trace.count - 1);
    if (to < from) return;
    ctx.lineWidth = 1.1;
    ctx.lineJoin = "round";
    for (let channel = 0; channel < 4; channel += 1) {
      ctx.strokeStyle = p.trace["ACGT"[channel]];
      ctx.beginPath();
      let drawing = false;
      for (let column = from; column <= to; column += 1) {
        const base = row.bases[column];
        if (base === "-" || base === " ") {
          drawing = false;
          continue;
        }
        const offset = (column - trace.first) * samples * 4;
        const cx = this.x(column);
        for (let s = 0; s < samples; s += 1) {
          const value = values[offset + s * 4 + channel];
          const px = cx + ((s + 0.5) / samples) * cw;
          const py = top + 2 + h - (value / 255) * h;
          if (drawing) ctx.lineTo(px, py);
          else {
            ctx.moveTo(px, py);
            drawing = true;
          }
        }
      }
      ctx.stroke();
    }
  }

  consensusWeak(column) {
    if (!this.consensusQual) return false;
    const quality = this.consensusQual[column];
    return quality !== 255 && quality < this.lowQuality;
  }

  // The lowest consensus quality over some columns, or null.
  consensusQuality(start, end) {
    if (!this.consensusQual) return null;
    let lowest = null;
    for (let column = start; column <= end; column += 1) {
      const quality = this.consensusQual[column];
      if (quality !== 255 && (lowest === null || quality < lowest))
        lowest = quality;
    }
    return lowest;
  }

  // How a read's cell compares: with the reference, or (pairwise) the consensus.
  cellState(row, column) {
    const base = row.bases[column];
    if (base === " ") return null;
    const expected = this.reference
      ? this.reference[column]
      : this.data.consensus[column];
    const quality = row.qual[column];
    const low = quality !== 255 && quality < this.lowQuality;
    if (
      base === expected ||
      (MIXED[expected] && MIXED[expected].includes(base))
    )
      return { base, kind: "agree", quality, low };
    if (this.skippedColumns.has(column))
      return { base, kind: "skipped", quality, low };
    if (base === "-") return { base, kind: "gap", quality, low };
    if (expected === "-") return { base, kind: "insert", quality, low };
    return { base, kind: "mismatch", quality, low };
  }

  drawBases(ctx, row, top, first, last, codeSize) {
    const p = this.palette;
    const cw = this.colWidth();
    const letters = cw >= LETTER_MIN_COL;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    const span = row.span;
    if (span && span[1] >= first && span[0] <= last) {
      ctx.fillStyle = p.faint;
      const x0 = Math.max(this.x(span[0]), GUTTER);
      ctx.fillRect(x0, top + 1, this.x(span[1] + 1) - x0, ROW.bases - 2);
    }
    for (let column = first; column <= last; column += 1) {
      const state = this.cellState(row, column);
      if (!state) continue;
      const cx = this.x(column);
      const mid = cx + cw / 2;
      const yMid = top + ROW.bases / 2 + 0.5;
      if (state.kind === "agree") {
        if (!letters) continue;
        ctx.font = `${codeSize}px ${p.codeFont}`;
        ctx.fillStyle = state.low ? p.soft : p.muted;
        if (state.base === "-") ctx.fillText("–", mid, yMid);
        else ctx.fillText(prefs.dots ? "·" : state.base, mid, yMid);
        continue;
      }
      if (state.kind === "skipped") {
        // Outvoted, or a non-voting call: shown, not flagged.
        if (state.base === "-") {
          ctx.fillStyle = "rgba(239, 68, 68, 0.1)";
          ctx.fillRect(cx + 0.5, top + 1, cw - 1, ROW.bases - 2);
        }
        if (!letters) continue;
        ctx.font = `${codeSize}px ${p.codeFont}`;
        ctx.fillStyle = p.soft;
        ctx.fillText(state.base === "-" ? "–" : state.base, mid, yMid);
        continue;
      }
      ctx.font = `600 ${codeSize}px ${p.codeFont}`;
      if (state.kind === "gap") {
        ctx.fillStyle = "rgba(239, 68, 68, 0.3)";
        ctx.fillRect(cx + 0.5, top + 1, cw - 1, ROW.bases - 2);
        if (letters) {
          ctx.fillStyle = p.dark ? "#fca5a5" : "#b91c1c";
          ctx.fillText("–", mid, yMid);
        }
        continue;
      }
      const fill =
        state.kind === "insert"
          ? INSERT_COLOUR
          : p.trace[state.base] || p.trace.N;
      if (state.low) {
        ctx.fillStyle = "rgba(245, 158, 11, 0.18)";
        ctx.fillRect(cx + 0.5, top + 1, cw - 1, ROW.bases - 2);
        ctx.strokeStyle = FLAG_COLOUR;
        ctx.lineWidth = 1;
        ctx.strokeRect(cx + 1, top + 1.5, cw - 2, ROW.bases - 3);
        if (letters) {
          ctx.fillStyle = fill;
          ctx.fillText(state.base, mid, yMid);
        }
      } else {
        ctx.fillStyle = fill;
        ctx.fillRect(cx + 0.5, top + 1, cw - 1, ROW.bases - 2);
        if (letters) {
          ctx.fillStyle = this.textOn(fill);
          ctx.fillText(state.base, mid, yMid);
        }
      }
    }
  }

  drawGutter(ctx, tops) {
    const p = this.palette;
    ctx.fillStyle = p.background;
    ctx.fillRect(0, 0, GUTTER, tops.height);
    ctx.fillStyle = p.faint;
    ctx.fillRect(GUTTER - 1, 0, 1, tops.height);
    this.clipRows(ctx, tops, 0, GUTTER, () =>
      this.drawLaneGutter(ctx, tops, false),
    );
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    const label = (
      text,
      y,
      size = 12,
      colour = p.muted,
      weight = "",
      room = GUTTER - 26,
    ) => {
      ctx.font = `${weight}${size}px ${p.font}`;
      ctx.fillStyle = colour;
      ctx.fillText(this.ellipsize(ctx, text, room), 12, y);
    };
    if (this.laneCount)
      label("Features", tops.features + (this.laneCount * ROW.lane) / 2);
    if (tops.translationLanes.length)
      label(
        "Translation",
        tops.translation + (tops.translationLanes.length * ROW.lane) / 2,
      );
    for (const [index, lane] of tops.frameLanes.entries()) {
      const entry = this.frameFeatures.find(
        (candidate) => candidate.feature.lane === lane,
      );
      label(
        entry && entry.mode === "consensus" ? entry.label : "Consensus frame",
        tops.frames + index * ROW.lane + ROW.lane / 2,
      );
    }
    if (tops.reference !== null)
      label(
        this.data.reference.name || "Reference",
        tops.reference + ROW.reference / 2,
        12,
        p.muted,
        "600 ",
      );
    label("Consensus", tops.consensus + ROW.consensus / 2);
    const traceOn = this.showTraceFor();
    const differing = new Set(
      tops.headings.length ? tops.order.slice(0, tops.headings[0].count) : [],
    );
    ctx.save();
    this.clipToRows(ctx, tops, 0, GUTTER);
    this.rows.forEach((row, index) => {
      if (this.hiddenRows.has(index) || !this.rowInView(tops, index)) return;
      const top = tops.rows[index] + ROW.gap;
      const height = tops.strip + (traceOn ? tops.trace : 0) + ROW.bases;
      const arrow = row.strand === "forward" ? "→" : "←";
      const middle = top + height / 2;
      // The picked read's name in bold; room left for its ⋯.
      const weight = index === this.selectedRow ? "700 " : "";
      const room = GUTTER - 12 - MENU_DOTS - 4;
      // Under the name: the read's difference where the reads are ordered by
      // one, or the file name where there's no short name for both.
      const under = differing.has(index)
        ? this.differenceText(row)
        : !row.shortName && row.source !== row.name
          ? row.source
          : "";
      if (traceOn && under) {
        const name = row.shortName || row.name;
        label(`${arrow} ${name}`, middle - 7, 12, p.text, weight, room);
        label(under, middle + 8, 11, p.muted, "", room);
      } else {
        label(`${arrow} ${row.label}`, middle, 12, p.text, weight, room);
      }
    });
    ctx.restore();
  }

  ellipsize(ctx, text, width) {
    if (ctx.measureText(text).width <= width) return text;
    let lo = 0;
    let hi = text.length;
    while (lo < hi) {
      const mid = Math.ceil((lo + hi) / 2);
      if (ctx.measureText(`${text.slice(0, mid)}…`).width <= width) lo = mid;
      else hi = mid - 1;
    }
    return `${text.slice(0, lo)}…`;
  }

  // Whole alignment: coverage, the reads as bars, disagreements as marks.
  drawWhole() {
    const ctx = this.ctx;
    const size = this.prepareCanvas(this.canvas, ctx);
    if (!size) return;
    const { width } = size;
    const p = this.palette;
    const tops = this.wholeLayout();
    const length = this.data.length;
    const scale = (width - GUTTER - 12) / Math.max(1, length);
    const wx = (column) => GUTTER + column * scale;
    this.wholeScale = scale;

    // Ruler in reference (or consensus) positions.
    const step = niceStep(scale, 70);
    ctx.font = `10px ${p.font}`;
    ctx.textAlign = "center";
    ctx.textBaseline = "alphabetic";
    ctx.fillStyle = p.muted;
    for (let column = 0; column < length; column += 1) {
      const position = this.positions[column];
      if (position === null || (position % step !== 0 && position !== 1))
        continue;
      // A label near either end stays whole (a circular reference shown from
      // 4,986 has 5,000 a few columns in).
      const label = fmt(position);
      const half = ctx.measureText(label).width / 2;
      const x = Math.min(
        Math.max(wx(column + 0.5), wx(0) + half),
        wx(length) - half,
      );
      ctx.fillText(label, x, tops.ruler + 10);
      ctx.fillRect(wx(column + 0.5) - 0.5, tops.ruler + 12, 1, 4);
    }

    for (const feature of this.features) {
      const y = tops.features + feature.lane * WHOLE.lane;
      ctx.fillStyle = feature.colour;
      for (const [a, b] of feature.parts)
        ctx.fillRect(
          wx(a),
          y + 1,
          Math.max(2, (b - a + 1) * scale),
          WHOLE.lane - 3,
        );
      const [a, b] = [
        Math.min(...feature.parts.map((part) => part[0])),
        Math.max(...feature.parts.map((part) => part[1])),
      ];
      const room = (b - a + 1) * scale - 8;
      ctx.font = `600 10px ${p.font}`;
      if (room > 30) {
        ctx.save();
        ctx.beginPath();
        ctx.rect(wx(a) + 4, y, room, WHOLE.lane);
        ctx.clip();
        ctx.fillStyle = feature.textColour;
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(feature.name, wx(a) + 4, y + WHOLE.lane / 2);
        ctx.restore();
      }
    }

    // Coverage: green where two or more reads agree to check each other.
    const maxDepth = Math.max(1, ...this.coverage);
    for (let column = 0; column < length; column += 1) {
      const depth = this.coverage[column];
      if (!depth) continue;
      const h = (depth / maxDepth) * WHOLE.coverage;
      ctx.fillStyle = depth >= 2 ? p.cover2 : p.cover1;
      ctx.fillRect(
        wx(column),
        tops.coverage + WHOLE.coverage - h,
        Math.max(scale, 1),
        h,
      );
    }
    ctx.fillStyle = p.faint;
    ctx.fillRect(
      GUTTER,
      tops.coverage + WHOLE.coverage,
      width - GUTTER - 12,
      1,
    );

    if (this.data.covered) {
      const [a, b] = this.data.covered;
      ctx.fillStyle = p.faint;
      ctx.fillRect(wx(a), tops.consensus, (b - a + 1) * scale, WHOLE.consensus);
    }
    for (const item of this.disagreements) {
      if (!["variant", "difference", "split"].includes(item.kind)) continue;
      ctx.fillStyle = KIND[item.kind].colour;
      ctx.fillRect(
        wx(item.start) - 1,
        tops.consensus - 2,
        Math.max(3, (item.end - item.start + 1) * scale),
        WHOLE.consensus + 4,
      );
    }

    ctx.save();
    this.clipToRows(ctx, tops, GUTTER, width);
    this.drawLaneBands(ctx, tops, GUTTER, width, true);
    this.rows.forEach((row, index) => {
      if (this.hiddenRows.has(index)) return;
      const top = tops.rows[index];
      if (top + WHOLE.read < tops.rowsTop || top > tops.height) return;
      const y = top + 5;
      const h = WHOLE.read - 10;
      if (row.span) {
        const [a, b] = row.span;
        const x0 = wx(a);
        const x1 = wx(b + 1);
        ctx.fillStyle = p.soft;
        ctx.beginPath();
        const head = Math.min(8, (x1 - x0) / 3);
        if (row.strand === "forward") {
          ctx.moveTo(x0, y);
          ctx.lineTo(x1 - head, y);
          ctx.lineTo(x1, y + h / 2);
          ctx.lineTo(x1 - head, y + h);
          ctx.lineTo(x0, y + h);
        } else {
          ctx.moveTo(x0 + head, y);
          ctx.lineTo(x1, y);
          ctx.lineTo(x1, y + h);
          ctx.lineTo(x0 + head, y + h);
          ctx.lineTo(x0, y + h / 2);
        }
        ctx.closePath();
        ctx.fill();
        this.drawWholeFrames(ctx, index, wx, scale, x0, x1, y, h);
      }
      for (const item of this.disagreements) {
        if (!item.rows.includes(index)) continue;
        ctx.fillStyle = KIND[item.kind].colour;
        ctx.fillRect(
          wx(item.start) - 1,
          y - 3,
          Math.max(3, (item.end - item.start + 1) * scale),
          h + 6,
        );
      }
    });
    ctx.restore();

    if (this.kept) {
      // The consensus ends trimmed off, greyed; the kept part's edges marked.
      const [keepFrom, keepTo] = this.kept;
      const top = tops.coverage;
      const bottom = tops.height;
      ctx.fillStyle = p.trimmed;
      if (keepFrom > 0)
        ctx.fillRect(wx(0), top, wx(keepFrom) - wx(0), bottom - top);
      if (keepTo < length - 1)
        ctx.fillRect(
          wx(keepTo + 1),
          top,
          wx(length) - wx(keepTo + 1),
          bottom - top,
        );
      ctx.fillStyle = p.keptEdge;
      ctx.fillRect(wx(keepFrom) - 1, top, 2, bottom - top);
      ctx.fillRect(wx(keepTo + 1) - 1, top, 2, bottom - top);
    }

    const current = this.disagreements[this.current];
    if (current) {
      ctx.fillStyle = p.text;
      ctx.fillRect(wx(current.start) - 0.5, 0, 1, tops.height);
    }

    ctx.fillStyle = p.background;
    ctx.fillRect(0, 0, GUTTER, tops.height);
    ctx.save();
    this.clipToRows(ctx, tops, 0, GUTTER);
    this.drawLaneGutter(ctx, tops, true);
    ctx.restore();
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    const label = (
      text,
      y,
      colour = p.muted,
      weight = "",
      room = GUTTER - 24,
    ) => {
      ctx.font = `${weight}12px ${p.font}`;
      ctx.fillStyle = colour;
      ctx.fillText(this.ellipsize(ctx, text, room), 12, y);
    };
    if (this.laneCount)
      label("Features", tops.features + (this.laneCount * WHOLE.lane) / 2);
    label(`Coverage (up to ${maxDepth})`, tops.coverage + WHOLE.coverage / 2);
    label("Consensus", tops.consensus + WHOLE.consensus / 2);
    ctx.save();
    this.clipToRows(ctx, tops, 0, GUTTER);
    this.rows.forEach((row, index) => {
      if (this.hiddenRows.has(index)) return;
      label(
        `${row.strand === "forward" ? "→" : "←"} ${row.label}`,
        tops.rows[index] + WHOLE.read / 2,
        p.text,
        index === this.selectedRow ? "700 " : "",
        GUTTER - 12 - MENU_DOTS - 4,
      );
    });
    ctx.restore();
    this.drawRowsEdge(ctx, tops, width);
  }

  // A read bar coloured by its frame inside coding features: green in frame,
  // red shifted or changed, hatched after a new stop.
  drawWholeFrames(ctx, index, wx, scale, x0, x1, y, h) {
    const frames = this.frameFeatures
      .map((entry) =>
        entry.mode === "reads" ? entry.rows[index] : entry.consensus,
      )
      .filter(Boolean);
    if (!frames.length) return;
    ctx.save();
    ctx.beginPath();
    ctx.rect(x0, y, x1 - x0, h);
    ctx.clip();
    for (const frame of frames) {
      for (const [a, b, state] of frame.codons) {
        ctx.fillStyle =
          state === "i"
            ? this.palette.dark
              ? "rgba(34, 197, 94, 0.7)"
              : "rgba(22, 163, 74, 0.6)"
            : state === "u"
              ? this.palette.soft
              : STOP_COLOUR;
        ctx.fillRect(wx(a), y, Math.max((b - a + 1) * scale, 1.5), h);
      }
      if (frame.after) {
        const [a, b] = frame.after;
        this.hatch(ctx, wx(a), wx(a), wx(b + 1), y, h);
      }
    }
    ctx.restore();
  }

  drawOverview() {
    const ctx = this.overviewCtx;
    const size = this.prepareCanvas(this.overview, ctx);
    if (!size) return;
    const { width, height } = size;
    const p = this.palette;
    const length = this.data.length;
    const scale = (width - 8) / Math.max(1, length);
    const ox = (column) => 4 + column * scale;
    this.overviewScale = scale;

    for (const feature of this.features) {
      ctx.fillStyle = feature.colour;
      for (const [a, b] of feature.parts)
        ctx.fillRect(
          ox(a),
          4 + Math.min(feature.lane, 2) * 5,
          Math.max(2, (b - a + 1) * scale),
          4,
        );
    }
    const rowsTop = 20;
    const rowStep = Math.max(
      2,
      Math.min(5, (height - rowsTop - 4) / Math.max(1, this.shownCount())),
    );
    let slot = 0;
    this.rows.forEach((row, index) => {
      if (this.hiddenRows.has(index)) return;
      const place = slot;
      slot += 1;
      if (!row.span) return;
      const [a, b] = row.span;
      const role = this.laneRole(index);
      ctx.fillStyle =
        role === "picked" ? p.accent : role === "hover" ? p.muted : p.soft;
      ctx.fillRect(
        ox(a),
        rowsTop + place * rowStep,
        (b - a + 1) * scale,
        Math.max(1.5, rowStep - 1.5),
      );
    });
    ctx.fillStyle = p.soft;
    for (const item of this.skipped)
      ctx.fillRect(
        ox(item.start),
        height - 9,
        Math.max(1, (item.end - item.start + 1) * scale),
        7,
      );
    for (const item of this.disagreements) {
      ctx.fillStyle = KIND[item.kind].colour;
      ctx.fillRect(
        ox(item.start),
        2,
        Math.max(2, (item.end - item.start + 1) * scale),
        height - 4,
      );
    }
    if (this.kept) {
      const [keepFrom, keepTo] = this.kept;
      ctx.fillStyle = p.trimmed;
      if (keepFrom > 0) ctx.fillRect(0, 0, ox(keepFrom), height);
      if (keepTo < length - 1)
        ctx.fillRect(ox(keepTo + 1), 0, width - ox(keepTo + 1), height);
      ctx.fillStyle = p.keptEdge;
      ctx.fillRect(ox(keepFrom) - 1, 0, 2, height);
      ctx.fillRect(ox(keepTo + 1) - 1, 0, 2, height);
    }
    // The part shown below.
    const visible = this.visibleColumns();
    const vx0 = ox(Math.max(0, this.offset));
    const vx1 = ox(Math.min(length, this.offset + visible));
    ctx.fillStyle = p.band;
    ctx.fillRect(vx0, 1, Math.max(4, vx1 - vx0), height - 2);
    ctx.strokeStyle = p.text;
    ctx.globalAlpha = 0.75;
    ctx.lineWidth = 1.5;
    ctx.strokeRect(vx0 + 0.75, 1, Math.max(4, vx1 - vx0) - 1.5, height - 2);
    ctx.globalAlpha = 1;
    ctx.lineWidth = 1;
  }

  // ---- status, counter and table -------------------------------------------

  // ---- showing and hiding reads (view only) -------------------------------

  applyHidden() {
    const filter = this.rowFilter;
    const hidden = new Set();
    if (filter) {
      if (filter.mode === "sample") {
        const sample = this.samples.findIndex(
          (entry) => entry.name === filter.sample,
        );
        if (sample >= 0)
          this.rows.forEach((_row, index) => {
            if (this.sampleOfRow[index] !== sample) hidden.add(index);
          });
      } else if (filter.mode === "read") {
        if (this.rows.some((row) => filter.sources.includes(row.source)))
          this.rows.forEach((row, index) => {
            if (!filter.sources.includes(row.source)) hidden.add(index);
          });
      } else {
        this.rows.forEach((row, index) => {
          if (filter.sources.includes(row.source)) hidden.add(index);
        });
      }
      // Nothing left to show, or nothing hidden (the reads changed): drop it.
      if (!hidden.size || hidden.size >= this.rows.length) {
        hidden.clear();
        this.rowFilter = null;
        if (this.data) rowFilters.delete(this.data.id);
      }
    }
    this.hiddenRows = hidden;
    this.updateViewBar();
  }

  isShown(index) {
    return !this.hiddenRows.has(index);
  }

  shownCount() {
    return this.rows.length - this.hiddenRows.size;
  }

  setRowFilter(filter) {
    let next = filter;
    if (next && next.mode === "hide" && this.rowFilter?.mode === "hide")
      next = {
        mode: "hide",
        sources: [...new Set([...this.rowFilter.sources, ...next.sources])],
      };
    const item = this.disagreements[this.current] || null;
    this.rowFilter = next;
    if (next) rowFilters.set(this.data.id, next);
    else rowFilters.delete(this.data.id);
    this.applyHidden();
    if (this.selectedRow !== null && !this.isShown(this.selectedRow))
      this.selectedRow = null;
    this.hoverRow = null;
    this.filterDisagreements();
    this.current = item ? this.disagreements.indexOf(item) : -1;
    this.applyZoom();
    this.renderTable();
    this.updateStatus();
    this.requestDraw();
  }

  updateViewBar() {
    const filter = this.rowFilter;
    this.viewBar.hidden = !filter;
    if (!filter) return;
    const total = this.rows.length;
    const shown = this.shownCount();
    const names = this.rows
      .filter(
        (_row, index) =>
          this.hiddenRows.has(index) === (filter.mode === "hide"),
      )
      .map((row) => row.label);
    const counted = "The consensus and the calls still count every read.";
    if (filter.mode === "sample")
      this.viewBarText.textContent = `Showing ${filter.sample}: ${shown} of ${total} reads. ${counted}`;
    else if (filter.mode === "read")
      this.viewBarText.textContent = `Showing ${names.join(", ")}: ${shown} of ${total} reads. ${counted}`;
    else
      this.viewBarText.textContent = `Hiding ${names.join(", ")}: ${shown} of ${total} reads shown. ${names.length === 1 ? "It still counts" : "They still count"} in the consensus and the calls.`;
  }

  requestRemove(index) {
    const row = this.rows[index];
    if (!this.setTrigger || !row) return;
    this.setTrigger("remove_read", { source: row.source });
    this.feedback(`Removing ${row.label}…`);
  }

  // "Worth a look" leaves out an assembly's outvoted and non-voting columns;
  // they stay dimmed in the reads and as short ticks in the overview.
  filterDisagreements() {
    const hidden = this.hiddenRows;
    const all = hidden.size
      ? this.allDisagreements.filter((item) =>
          item.rows.some((row) => !hidden.has(row)),
        )
      : this.allDisagreements;
    this.hiddenOnly = this.allDisagreements.length - all.length;
    const skipping = this.canStep && !prefs.stepAll;
    this.disagreements = skipping
      ? all.filter((item) => !SKIPPED.has(item.kind))
      : all;
    this.skipped = skipping ? all.filter((item) => SKIPPED.has(item.kind)) : [];
    this.skippedColumns = new Set();
    for (const item of this.skipped)
      for (let column = item.start; column <= item.end; column += 1)
        this.skippedColumns.add(column);
    const listed = all.filter((item) => !SKIPPED.has(item.kind)).length;
    // One count when both would say the same.
    this.stepGroup.hidden = !this.canStep || listed === all.length;
    if (this.canStep) {
      const [look, every] = this.stepBtns;
      look.textContent = `Worth a look · ${fmt(listed)}`;
      every.textContent = `Everything · ${fmt(all.length)}`;
      look.title = this.reference
        ? `Variants, splits and N, and differences the reads back with Q${this.judged} or more`
        : `N and mixed bases, and calls against the consensus worth Q${this.judged} or more`;
      for (const button of this.stepBtns)
        button.setAttribute(
          "aria-pressed",
          String((button.dataset.step === "all") === prefs.stepAll),
        );
    }
  }

  setStepAll(stepAll) {
    if (prefs.stepAll === stepAll) return;
    const item = this.disagreements[this.current] || null;
    prefs.stepAll = stepAll;
    savePrefs();
    this.filterDisagreements();
    const column = item ? item.start : this.selected;
    this.current =
      column === null
        ? -1
        : this.disagreements.findIndex(
            (entry) => entry.start <= column && entry.end >= column,
          );
    this.renderTable();
    this.updateStatus();
    this.requestDraw();
  }

  listNote() {
    const parts = [];
    if (this.skipped.length) {
      const counts = { outvoted: 0, no_vote: 0, weak: 0 };
      for (const item of this.skipped) counts[item.kind] += 1;
      const left = [];
      if (counts.weak)
        left.push(
          `${fmt(counts.weak)} weak call${counts.weak === 1 ? "" : "s"} below Q${this.judged}`,
        );
      if (counts.outvoted)
        left.push(`${fmt(counts.outvoted)} outvoted by better reads`);
      if (counts.no_vote)
        left.push(
          `${fmt(counts.no_vote)} with only N or mixed-base calls, which don't vote`,
        );
      parts.push(`Not listed: ${left.join(", ")}.`);
    }
    if (this.hiddenOnly)
      parts.push(
        `${fmt(this.hiddenOnly)} more only in hidden reads, not listed.`,
      );
    const trimmed = this.trimmedDisagreements;
    if (trimmed)
      parts.push(
        `${fmt(trimmed)} more disagreement${trimmed === 1 ? "" : "s"} in the trimmed ends of the consensus, not listed.`,
      );
    return parts.join(" ");
  }

  updateCounter() {
    const count = this.disagreements.length;
    const looking = !this.stepGroup.hidden && !prefs.stepAll;
    this.counterEl.textContent = count
      ? this.current >= 0
        ? `Disagreement ${this.current + 1} of ${count}`
        : looking
          ? `${count} worth a look`
          : `${count} disagreement${count === 1 ? "" : "s"}`
      : looking
        ? "Nothing worth a look"
        : "No disagreements";
    this.prevBtn.disabled = !count;
    this.nextBtn.disabled = !count;
  }

  positionText(start, end) {
    const positions = [];
    for (let column = start; column <= end; column += 1)
      if (this.positions[column] !== null)
        positions.push(this.positions[column]);
    const noun = this.reference ? "" : "consensus ";
    if (!positions.length) {
      const before = this.neighbourPosition(start, -1);
      const after = this.neighbourPosition(end, 1);
      if (before !== null && after !== null)
        return `between ${noun}${fmt(before)} and ${fmt(after)}`;
      return `column ${fmt(start + 1)}`;
    }
    const a = positions[0];
    const b = positions[positions.length - 1];
    return a === b ? `${noun}${fmt(a)}` : `${noun}${fmt(a)}–${fmt(b)}`;
  }

  neighbourPosition(column, step) {
    for (let k = column + step; k >= 0 && k < this.data.length; k += step)
      if (this.positions[k] !== null) return this.positions[k];
    return null;
  }

  cellsText(start, end, rowIndices) {
    return rowIndices.map((index) => {
      const row = this.rows[index];
      let bases = "";
      let minQ = null;
      for (let column = start; column <= end; column += 1) {
        const base = row.bases[column];
        bases += base === " " ? "" : base;
        const quality = row.qual[column];
        if (quality !== 255)
          minQ = minQ === null ? quality : Math.min(minQ, quality);
      }
      return { row, bases: bases || "–", quality: minQ };
    });
  }

  // What to say when there is nothing to step through.
  agreeText() {
    if (this.data.row_noun) return "No disagreements";
    if (this.skipped.length)
      return this.reference
        ? "Nothing worth a look: every difference here is a weak call, outvoted, or only N and mixed-base calls."
        : "Nothing worth a look: every disagreement here is outvoted or only N and mixed-base calls.";
    if (this.reference)
      return "The reads agree with the reference everywhere they cover it.";
    if (this.kept || this.trimmedDisagreements)
      return "The reads agree everywhere in the kept consensus.";
    return this.rows.length === 2
      ? "The two reads agree everywhere they overlap."
      : "The reads agree everywhere they overlap.";
  }

  updateStatus() {
    const data = this.data;
    this.badgeEl.replaceChildren();
    this.openBtn.hidden = true;
    this.moreBtn.hidden = true;
    this.openTarget = null;
    let start = null;
    let end = null;
    let item = null;
    if (this.selected !== null) {
      start = this.selected;
      end = this.selected;
      item =
        this.allDisagreements.find(
          (entry) => entry.start <= start && entry.end >= start,
        ) || null;
    } else if (this.current >= 0) {
      item = this.disagreements[this.current];
      start = item.start;
      end = item.end;
    }
    if (start === null) {
      const counts = {};
      for (const entry of this.disagreements)
        counts[entry.kind] = (counts[entry.kind] || 0) + 1;
      const parts = Object.entries(counts).map(([kind, count]) =>
        kindCount(kind, count),
      );
      this.whereEl.textContent = this.hiddenRows.size
        ? `${this.shownCount()} of ${this.rows.length} ${this.rowNoun(2)} shown`
        : `${this.rows.length} ${this.rowNoun(this.rows.length)}`;
      this.detailEl.textContent =
        this.pickedCovering(null) !== null
          ? this.pickedText(this.selectedRow, null, null)
          : parts.length
            ? parts.join(" · ")
            : this.agreeText();
      if (!parts.length && !this.skipped.length && this.rows.length > 1)
        this.badgeEl.appendChild(
          el("span", "abi-tv-badge abi-tv-badge-ok", "✓"),
        );
      this.renderAlleles(null, null);
      return;
    }
    if (item) {
      const kind = KIND[item.kind];
      this.badgeEl.appendChild(
        el("span", `abi-tv-badge abi-tv-badge-${kind.tone}`, kind.label),
      );
    }
    const where = this.positionText(start, end);
    let whereText = /^\d/.test(where)
      ? `Reference ${where}`
      : where.charAt(0).toUpperCase() + where.slice(1);
    // The reference's base goes with where it is: "Reference 49: G".
    if (this.reference) {
      const reference = this.reference.slice(start, end + 1);
      whereText += `: ${reference.replaceAll("-", "–") || "–"}`;
    }
    this.whereEl.textContent = whereText;
    const covering = this.rows
      .map((row, index) => index)
      .filter((index) => {
        if (!this.isShown(index)) return false;
        for (let column = start; column <= end; column += 1)
          if (this.rows[index].bases[column] !== " ") return true;
        return false;
      });
    // Three parts, set apart: the column (where, its reference base, and its
    // consensus quality, run and effect), the picked read's call, the reads.
    const column = [];
    const consensusQuality = this.consensusQuality(start, end);
    if (consensusQuality !== null)
      column.push(`consensus Q${consensusQuality}`);
    if (item?.run) column.push(this.runText(item.run));
    if (item?.feature) column.push(`${item.feature}: ${this.effectText(item)}`);
    if (item?.why) column.push(item.why);
    const picked = this.pickedCovering(null);
    const pickedPart =
      picked !== null ? [this.pickedText(picked, start, end)] : [];
    const reads = [];
    // With several samples the allele panel below lists what each one has.
    const panel = this.renderAlleles(start, end);
    if (!covering.length) reads.push("no reads here");
    else if (panel)
      reads.push(`${covering.length} ${this.rowNoun(covering.length)}`);
    else
      for (const { row, bases, quality } of this.cellsText(
        start,
        end,
        covering.filter((index) => index !== picked),
      ))
        reads.push(
          `${row.label} ${bases.replaceAll("-", "–")}${quality === null ? "" : ` (Q${quality})`}`,
        );
    this.detailEl.replaceChildren(
      ...[
        [column, "abi-av-part-column"],
        [pickedPart, "abi-av-part-picked"],
        [reads, "abi-av-part-reads"],
      ]
        .filter(([texts]) => texts.length)
        .map(([texts, kind]) =>
          el("span", `abi-av-part ${kind}`, texts.join(" · ")),
        ),
    );
    // Open the picked read when it covers the column, else the one that
    // disagrees, else the first.
    const target =
      picked !== null && covering.includes(picked)
        ? picked
        : item?.rows?.length
          ? item.rows[0]
          : covering[0];
    if (target !== undefined && this.setTrigger) {
      const info = this.readAt(target, start);
      this.openTarget = { row: target, column: start };
      const custom = this.openLabel(target);
      this.openBtn.textContent = custom
        ? `${custom}: ${this.rows[target].label}`
        : info && info.number !== null
          ? `Open ${this.rows[target].label} at base ${fmt(info.number)}`
          : `Open ${this.rows[target].label} in Sequence Viewer`;
      this.openBtn.hidden = false;
    }
    this.moreBtn.hidden = !this.setTrigger;
  }

  runText(run) {
    return `in ${run.text} ${fmt(run.first)}–${fmt(run.last)}`;
  }

  rowNames(indices) {
    const names = indices.map((index) => this.rows[index].label);
    return names.length > 3
      ? `${names.slice(0, 2).join(", ")} +${names.length - 2}`
      : names.join(", ");
  }

  // "Arg299Glyfs*4", "… (with 1,107)", or one effect per group of reads.
  effectText(item) {
    if (item.effects)
      return item.effects
        .map(
          (entry) =>
            `${this.rowNames(entry.rows)} ${entry.name}${entry.with.length ? ` (with ${entry.with.join(", ")})` : ""}`,
        )
        .join("; ");
    if (!item.effect) return "no effect named";
    return item.with && item.with.length
      ? `${item.effect} (with ${item.with.join(", ")})`
      : item.effect;
  }

  lines(className, main, subs) {
    const td = el("td", className);
    td.appendChild(el("div", "", main));
    for (const sub of subs)
      if (sub) td.appendChild(el("div", "abi-av-sub", sub));
    return td;
  }

  renderTable() {
    const rows = this.disagreements.map((item, index) => {
      const tr = el("tr");
      tr.tabIndex = 0;
      tr.dataset.index = String(index);
      tr.title = "Click to show the bases; right-click to open a read here";
      const kind = KIND[item.kind];
      const reference = this.reference
        ? this.reference.slice(item.start, item.end + 1).replaceAll("-", "–")
        : "";
      const consensus = this.data.consensus
        .slice(item.start, item.end + 1)
        .replaceAll("-", "–")
        .trim();
      const reads = this.cellsText(item.start, item.end, item.rows);
      const readText = reads
        .slice(0, 3)
        .map(
          ({ row, bases, quality }) =>
            `${row.label}: ${bases.replaceAll("-", "–")}${quality === null ? "" : ` (Q${quality})`}`,
        )
        .join(" · ");
      const more = reads.length > 3 ? ` · +${reads.length - 3} more` : "";
      const call = el("td");
      call.appendChild(
        el("span", `abi-tv-badge abi-tv-badge-${kind.tone}`, kind.label),
      );
      let effect;
      if (item.effects) {
        effect = el("td");
        for (const entry of item.effects) {
          const line = el("div");
          line.append(
            el("span", "abi-av-sub", `${this.rowNames(entry.rows)}: `),
            el("span", "abi-av-strong", entry.name),
          );
          effect.appendChild(line);
          if (entry.with.length)
            effect.appendChild(
              el("div", "abi-av-sub", `with ${entry.with.join(", ")}`),
            );
        }
      } else {
        effect = this.lines("", item.effect || "—", [
          item.with && item.with.length ? `with ${item.with.join(", ")}` : "",
        ]);
        if (item.effect) effect.firstChild.className = "abi-av-strong";
      }
      tr.append(
        this.lines("abi-av-num", this.positionText(item.start, item.end), [
          item.run ? this.runText(item.run) : "",
        ]),
        el("td", "abi-av-code", reference || "—"),
        el("td", "abi-av-code", consensus || "—"),
        el("td", "", readText + more),
        el("td", "", item.feature || "—"),
        effect,
        call,
      );
      return tr;
    });
    if (!rows.length) {
      const tr = el("tr");
      const td = el("td", "abi-av-empty", this.agreeText());
      td.colSpan = 7;
      tr.appendChild(td);
      rows.push(tr);
    }
    const note = this.listNote();
    this.trimmedNote.hidden = !note;
    this.trimmedNote.textContent = note;
    this.tableBody.replaceChildren(...rows);
    this.markTable();
    this.applyTab();
  }

  // One row per protein a group of samples makes from a coding feature, each
  // sample's reads read together (see _sample_rows).
  sampleNames(indices) {
    return indices
      .map((index) => {
        const sample = this.samples[index];
        if (!sample) return "";
        const strands = sample.rows.map((row) => this.rows[row].strand);
        return `${sample.name} ${this.strandArrows(strands)}`.trim();
      })
      .join(", ");
  }

  renderProteins() {
    const rows = [];
    for (const protein of this.sampleProteins) {
      if (!protein.changed) continue;
      for (const group of protein.groups) {
        const tr = el("tr");
        const covers = group.complete
          ? ""
          : `covers codons ${fmt(group.codons[0])}–${fmt(group.codons[1])}`;
        const change = this.lines("", group.name, [group.detail, covers]);
        change.firstChild.className = "abi-av-strong";
        const pill = el("td");
        pill.appendChild(
          el(
            "span",
            `abi-tv-badge abi-tv-badge-${PROTEIN_PILL[group.status] || "neutral"}`,
            this.proteinLabel(group),
          ),
        );
        if (!group.complete && group.length !== null)
          pill.title = "Assumes the part no read covers matches the reference";
        tr.append(
          el("td", "", this.sampleNames(group.samples)),
          el("td", "", protein.name),
          change,
          pill,
          // What changed the protein: indels, and bases changed in a codon.
          el(
            "td",
            "",
            (group.causes || group.indels).length
              ? (group.causes || group.indels).join(" · ")
              : "–",
          ),
        );
        rows.push(tr);
      }
    }
    this.proteinBody.replaceChildren(...rows);
    this.proteinsEl.hidden = !rows.length;
    this.proteinCount = rows.length;
    // In the bottom pane the tab names the table.
    const note =
      this.samples.length > 1
        ? `${this.samples.length} samples, each read in its own frame`
        : "";
    this.proteinNote.textContent = note && !this.panes ? `· ${note}` : note;
  }

  proteinLabel(group) {
    const length =
      group.length === null
        ? null
        : `${fmt(group.length)} of ${fmt(group.reference_length)} aa`;
    switch (group.status) {
      case "frameshift":
        return length ? `Truncated · ${length}` : "Out of frame";
      case "nonsense":
        return `Truncated · ${length}`;
      case "in_frame":
        return `In frame · ${fmt(group.length)} aa`;
      case "missense":
        return "Amino acids changed";
      case "synonymous":
        return "Same protein";
      default:
        return "Same as reference";
    }
  }

  markTable() {
    for (const tr of this.tableBody.querySelectorAll("tr[data-index]"))
      tr.classList.toggle(
        "abi-av-current",
        Number(tr.dataset.index) === this.current,
      );
    this.markMatrix();
  }

  // ---- samples: a tree and how alike they are ------------------------------------
  //
  // data.tree (abi_sauce.sample_tree): tips (samples, and the reference), the
  // differences and bases compared for every pair, identical groups, and two
  // unrooted trees as edges: "each" (one tip per sample) and "merged" (one
  // per group of identical samples). The tree is rooted here.

  treeMerged() {
    return (
      prefs.treeMerge && this.tree.groups.some((group) => group.length > 1)
    );
  }

  treeVariant() {
    return this.treeMerged() ? this.tree.merged : this.tree.each;
  }

  // A tip's group (identical samples), as tip indices; itself when alone.
  treeGroupOf(tip) {
    return this.tree.groups.find((group) => group.includes(tip)) || [tip];
  }

  // The tips a shown tip stands for: its group when merged.
  treeTipMembers(tip) {
    return this.treeMerged() ? this.treeGroupOf(tip) : [tip];
  }

  // The root: "mid", or a tip's index. It is kept by the tip's name, so that
  // it stays on the same sample when the tips change (by sample name or each
  // read); a sample no longer there falls back to the default.
  treeRootKey() {
    const saved = treeRoots.get(this.data.id);
    if (saved === "mid") return "mid";
    if (saved !== undefined) {
      const tip = this.tree.tips.findIndex((item) => item.name === saved);
      if (tip >= 0 && this.tree.members.includes(tip)) return tip;
    }
    const reference = this.tree.reference;
    return reference !== null && this.tree.members.includes(reference)
      ? reference
      : "mid";
  }

  treeTipName(tip) {
    const extra = this.treeTipMembers(tip).length - 1;
    return `${this.shortName(tip)}${extra ? ` +${extra}` : ""}`;
  }

  // What every sample's name shares at its start or its end ("_LCO1490"),
  // cut at a separator, so the names shown are only what tells them apart.
  // The full names are in tooltips, the detail line and the Newick and CSV.
  treeAffixes() {
    const names = this.tree.tips
      .filter((tip) => tip.kind === "sample")
      .map((tip) => tip.name);
    if (names.length < 2) return { prefix: "", suffix: "" };
    let prefix = names[0];
    let suffix = names[0];
    for (const name of names) {
      while (prefix && !name.startsWith(prefix)) prefix = prefix.slice(0, -1);
      while (suffix && !name.endsWith(suffix)) suffix = suffix.slice(1);
    }
    const separators = "_-. ";
    while (prefix && !separators.includes(prefix[prefix.length - 1]))
      prefix = prefix.slice(0, -1);
    while (suffix && !separators.includes(suffix[0])) suffix = suffix.slice(1);
    if (prefix.length < 3) prefix = "";
    if (suffix.length < 3) suffix = "";
    // Every name keeps at least two characters of its own.
    if (names.some((name) => name.length - prefix.length - suffix.length < 2))
      prefix = "";
    if (names.some((name) => name.length - suffix.length < 2)) suffix = "";
    return { prefix, suffix };
  }

  shortName(tip) {
    const item = this.tree.tips[tip];
    if (item.kind !== "sample" || !this.treeTrim) return item.name;
    const { prefix, suffix } = this.treeTrim;
    let name = item.name;
    if (prefix && name.startsWith(prefix)) name = name.slice(prefix.length);
    if (suffix && name.endsWith(suffix))
      name = name.slice(0, name.length - suffix.length);
    return name || item.name;
  }

  // The shown tree, rooted: {node, len, support, children}, tips first by
  // their index in the variant's tips.
  rootedTree(variant = this.treeVariant()) {
    const count = variant.tips.length;
    if (!count) return null;
    if (count === 1) return { node: 0, len: 0, support: null, children: [] };
    const adjacent = new Map();
    const add = (a, b, len, support) => {
      if (!adjacent.has(a)) adjacent.set(a, []);
      adjacent.get(a).push({ to: b, len: Math.max(0, len), support });
    };
    for (const [a, b, len, support] of variant.edges) {
      add(a, b, len, support);
      add(b, a, len, support);
    }
    const key = this.treeRootKey();
    let rootTip = key === "mid" ? -1 : variant.tips.indexOf(key);
    if (key !== "mid" && rootTip < 0) {
      // Merged into another tip: root at that one.
      const group = this.treeGroupOf(key);
      rootTip = variant.tips.findIndex((tip) => group.includes(tip));
    }
    let u;
    let v;
    let at;
    // Every sample identical: no branch to root on.
    const star = {
      node: -1,
      len: 0,
      support: null,
      children: variant.tips.map((_tip, node) => ({
        node,
        len: 0,
        support: null,
        children: [],
      })),
    };
    // Identical samples fan out from one node (the Each tree): rooting at
    // one of them roots at the set, on the branch to the rest of the tree.
    const fan = (() => {
      if (key === "mid" || rootTip < 0) return null;
      const group = this.treeGroupOf(key);
      if (group.length < 2) return null;
      const node = adjacent.get(rootTip)[0].to;
      const out = adjacent
        .get(node)
        .filter(
          (edge) => !(edge.to < count && group.includes(variant.tips[edge.to])),
        );
      return { node, out };
    })();
    if (fan && fan.out.length === 1) {
      u = fan.node;
      v = fan.out[0].to;
      at = fan.out[0].len / 2;
    } else if (fan && !fan.out.length) {
      return star;
    } else if (rootTip >= 0) {
      // On the tip's own branch, halfway along.
      const [edge] = adjacent.get(rootTip);
      u = rootTip;
      v = edge.to;
      at = edge.len / 2;
    } else {
      // Midpoint: halfway along the longest path between two tips.
      const walk = (start) => {
        const dist = new Map([[start, 0]]);
        const parent = new Map([[start, -1]]);
        const stack = [start];
        while (stack.length) {
          const node = stack.pop();
          for (const edge of adjacent.get(node) || [])
            if (!dist.has(edge.to)) {
              dist.set(edge.to, dist.get(node) + edge.len);
              parent.set(edge.to, node);
              stack.push(edge.to);
            }
        }
        let far = start;
        for (const [node, value] of dist)
          if (node < count && value > dist.get(far)) far = node;
        return { far, dist, parent };
      };
      const first = walk(0).far;
      const { far, dist, parent } = walk(first);
      if (!(dist.get(far) > 0)) return star;
      const half = dist.get(far) / 2;
      let node = far;
      while (parent.get(node) !== first && dist.get(parent.get(node)) > half)
        node = parent.get(node);
      u = node;
      v = parent.get(node);
      at = dist.get(node) - half;
      if (v === -1) {
        const [edge] = adjacent.get(u);
        v = edge.to;
        at = 0;
      }
    }
    const between = adjacent.get(u).find((edge) => edge.to === v);
    const build = (node, from, len, support) => ({
      node,
      len,
      support,
      children: (adjacent.get(node) || [])
        .filter((edge) => edge.to !== from)
        .map((edge) => build(edge.to, node, edge.len, edge.support)),
    });
    // The root's two branches share one split: its support isn't drawn.
    return {
      node: -1,
      len: 0,
      support: null,
      children: [
        build(u, v, at, null),
        build(v, u, Math.max(0, between.len - at), null),
      ],
    };
  }

  // Order the branches (smaller clades first) and place every node: tips
  // one row apart, x from the root.
  layoutTree(root) {
    const count = (node) =>
      (node.tips = node.children.length
        ? node.children.reduce((sum, child) => sum + count(child), 0)
        : 1);
    count(root);
    const tips = [];
    let depth = 0;
    const place = (node, x) => {
      node.x = x + node.len;
      depth = Math.max(depth, node.x);
      if (!node.children.length) {
        node.y = tips.length;
        tips.push(node);
        return;
      }
      node.children.sort((a, b) => a.tips - b.tips);
      for (const child of node.children) place(child, node.x);
      node.y =
        (node.children[0].y + node.children[node.children.length - 1].y) / 2;
    };
    place(root, 0);
    return { tips, depth };
  }

  pairText(a, b) {
    const tree = this.tree;
    const compared = tree.compared[a][b];
    const events = tree.events[a][b];
    if (compared < tree.min_shared)
      return compared ? `share only ${fmt(compared)} bases` : "don't overlap";
    const noun = events === 1 ? "difference" : "differences";
    const identity = ((compared - events) / compared) * 100;
    return `${fmt(events)} ${noun} in ${fmt(compared)} bp (${identity.toFixed(2)}% identical)`;
  }

  // The matrix's value for a pair: % identity or differences.
  pairValue(a, b) {
    const tree = this.tree;
    if (a === b) return { text: "—", level: null };
    const compared = tree.compared[a][b];
    const events = tree.events[a][b];
    if (compared < tree.min_shared) return { text: "·", level: null };
    const identity = ((compared - events) / compared) * 100;
    const level =
      events === 0
        ? 5
        : identity >= 99.5
          ? 4
          : identity >= 99
            ? 3
            : identity >= 98
              ? 2
              : identity >= 95
                ? 1
                : 0;
    const shown =
      prefs.treeValues === "differences"
        ? fmt(events)
        : (Math.floor(identity * 10) / 10).toFixed(1);
    return { text: shown, level };
  }

  renderTree() {
    this.treeEl.hidden = !this.tree && !this.treeHint;
    this.treeEl.classList.toggle("abi-av-tree-empty", !this.tree);
    if (!this.tree) {
      this.treeFigure.replaceChildren();
      if (this.treeHint) {
        const count = this.samples.length;
        const names =
          count <= 3
            ? ` (${this.samples.map((sample) => sample.name).join(", ")})`
            : "";
        this.treeNote.replaceChildren(
          `The ${fmt(this.rows.length)} reads make ${fmt(count)} sample${count === 1 ? "" : "s"}${names}: too few for a tree. Each read makes every read its own sample.`,
        );
      }
      return;
    }
    const tree = this.tree;
    this.treeTrim = this.treeAffixes();
    const variant = this.treeVariant();
    const hasGroups = tree.groups.some((group) => group.length > 1);
    for (const button of this.treeEl.querySelectorAll("[data-tree-beside]"))
      button.setAttribute(
        "aria-pressed",
        String(button.dataset.treeBeside === prefs.treeBeside),
      );
    for (const button of this.treeEl.querySelectorAll("[data-tree-values]"))
      button.setAttribute(
        "aria-pressed",
        String(button.dataset.treeValues === prefs.treeValues),
      );
    for (const button of this.treeEl.querySelectorAll("[data-tree-merge]"))
      button.setAttribute(
        "aria-pressed",
        String((button.dataset.treeMerge === "one") === prefs.treeMerge),
      );
    this.treeEl.querySelector(".abi-av-tree-values").hidden =
      prefs.treeBeside !== "matrix";
    this.treeEl.querySelector(".abi-av-tree-merge").hidden = !hasGroups;

    // Root: the midpoint, or a tip of the tree shown.
    const key = this.treeRootKey();
    this.treeRootSelect.replaceChildren(
      el("option", "", "Midpoint"),
      ...variant.tips.map((tip) => {
        const option = el(
          "option",
          "",
          tree.tips[tip].kind === "reference"
            ? `${tree.tips[tip].name} (reference)`
            : this.treeTipName(tip),
        );
        option.value = String(tip);
        return option;
      }),
    );
    this.treeRootSelect.options[0].value = "mid";
    const rootValue =
      key === "mid"
        ? "mid"
        : String(
            variant.tips.find((tip) => this.treeGroupOf(key).includes(tip)) ??
              "mid",
          );
    this.treeRootSelect.value = rootValue;

    const rooted = this.rootedTree();
    const { tips, depth } = rooted
      ? this.layoutTree(rooted)
      : { tips: [], depth: 0 };
    this.treeShown = { rooted, tips, depth, variant };
    this.renderTreeTable(tips.map((node) => variant.tips[node.node]));

    const range = tree.compared_range;
    const root =
      rootValue === "mid"
        ? "rooted at the midpoint"
        : `rooted at ${tree.tips[Number(rootValue)].name}`;
    // One line: how pairs are compared, the tree, its support.
    const parts = [
      `Pairs compared where both are read at Q${tree.min_quality}+` +
        (range
          ? ` (${range[0] === range[1] ? fmt(range[0]) : `${fmt(range[0])}–${fmt(range[1])}`} bp)`
          : "") +
        "; an indel counts once",
      `neighbour-joining, ${root}`,
    ];
    if (variant.replicates)
      parts.push(
        `on branches, bootstrap % of ${fmt(variant.replicates)} (from 50)`,
      );
    const { prefix, suffix } = this.treeTrim;
    if (prefix || suffix)
      parts.push(
        `names shown without ${[prefix && `“${prefix}”`, suffix && `“${suffix}”`].filter(Boolean).join(" and ")}, which every sample has`,
      );
    parts[parts.length - 1] += ".";
    this.treeNote.replaceChildren(parts.join(" · "));
    if (tree.left_out.length) {
      // Folded: with many samples the reasons run to several lines.
      const details = el("details", "abi-av-tree-left");
      details.open = Boolean(this.treeLeftOpen);
      details.appendChild(
        el("summary", "", `${fmt(tree.left_out.length)} left out: why`),
      );
      const list = el("ul");
      for (const item of tree.left_out)
        list.appendChild(
          el("li", "", `${tree.tips[item.tip].name}: ${item.why}`),
        );
      details.appendChild(list);
      details.addEventListener("toggle", () => {
        this.treeLeftOpen = details.open;
        requestAnimationFrame(() => this.drawTreeFigure());
      });
      this.treeNote.append(" ", details);
    }
    if (this.treeModalOpen)
      this.treeModalTitle.textContent = this.treeModalText();
    this.renderTreeDetail();
    this.drawTreeFigure();
  }

  // The matrix (or groups), one row per tip in the tree's order.
  renderTreeTable(order) {
    const tree = this.tree;
    const head = el("tr");
    const body = [];
    this.treeOrder = order;
    // Identical samples get a letter, in the tree's order, top to bottom;
    // a sample like no other has none.
    const letters = new Map();
    for (const tip of order) {
      const group = this.treeGroupOf(tip);
      if (group.length > 1 && !letters.has(group))
        letters.set(group, this.groupLetter(letters.size));
    }
    const letterOf = (tip) => letters.get(this.treeGroupOf(tip)) || "";
    // The others a row's sample is identical to (its group, less itself).
    const others = (tip) =>
      this.treeGroupOf(tip).filter((member) => member !== tip);
    // The reference (or a tip it is merged into) is marked as such.
    const isReference = (tip) =>
      this.treeTipMembers(tip).some(
        (member) => tree.tips[member].kind === "reference",
      );
    const nameCell = (tip) => {
      const th = el("th", "abi-av-tree-rowhead", this.treeTipName(tip));
      th.title = this.treeTipMembers(tip)
        .map((member) => tree.tips[member].name)
        .join("\n");
      if (isReference(tip)) {
        th.classList.add("abi-av-tree-ref");
        th.append(" ", el("span", "abi-av-tree-reftag", "reference"));
      }
      return th;
    };
    this.treeTable.classList.toggle(
      "abi-av-tree-matrix",
      prefs.treeBeside === "matrix",
    );
    if (prefs.treeBeside === "matrix") {
      head.appendChild(el("th", "abi-av-tree-corner", ""));
      for (const tip of order) {
        const th = el("th", "abi-av-tree-colhead");
        th.appendChild(el("span", "", this.treeTipName(tip)));
        th.title = tree.tips[tip].name;
        if (isReference(tip)) th.classList.add("abi-av-tree-ref");
        head.appendChild(th);
      }
      for (const tip of order) {
        const tr = el("tr");
        tr.dataset.tip = String(tip);
        tr.appendChild(nameCell(tip));
        for (const other of order) {
          const { text, level } = this.pairValue(tip, other);
          const td = el("td", "abi-av-num", text);
          if (tip !== other)
            td.title = `${tree.tips[tip].name} and ${tree.tips[other].name}: ${this.pairText(tip, other)}`;
          if (level !== null) {
            td.dataset.level = String(level);
            td.dataset.pair = `${tip},${other}`;
          }
          tr.appendChild(td);
        }
        body.push(tr);
      }
    } else if (prefs.treeBeside === "names") {
      // One tip each: say which are identical (merged tips say "+N").
      const marks = !this.treeMerged() && letters.size > 0;
      head.appendChild(el("th", "", "Sample"));
      if (marks) head.appendChild(el("th", "", "Identical"));
      for (const tip of order) {
        const tr = el("tr");
        tr.dataset.tip = String(tip);
        tr.appendChild(nameCell(tip));
        const same = others(tip);
        if (marks)
          tr.appendChild(
            el(
              "td",
              "abi-av-sub",
              same.length
                ? `${letterOf(tip)} · ${fmt(same.length + 1)} alike`
                : "",
            ),
          );
        body.push(tr);
      }
    } else {
      const reference = tree.reference;
      const changes = Array.isArray(tree.changes);
      for (const label of [
        "Group",
        "Sample",
        "Identical to",
        changes ? `Changes from ${tree.tips[reference].name}` : "Closest",
      ])
        head.appendChild(el("th", "", label));
      for (const tip of order) {
        const tr = el("tr");
        tr.dataset.tip = String(tip);
        tr.appendChild(el("td", "abi-av-tree-group", letterOf(tip)));
        tr.appendChild(nameCell(tip));
        // A few names, then how many more: the full list is in the tooltip
        // and the detail line when the row is picked.
        const same = others(tip);
        const shown = same.slice(0, 3).map((member) => this.shortName(member));
        const sameCell = el(
          "td",
          "",
          same.length
            ? shown.join(", ") +
                (same.length > shown.length
                  ? ` and ${fmt(same.length - shown.length)} more`
                  : "")
            : "—",
        );
        if (same.length)
          sameCell.title = same
            .map((member) => tree.tips[member].name)
            .join("\n");
        tr.appendChild(sameCell);
        let what;
        if (changes) {
          const change = tree.changes[tip];
          what =
            tip === reference
              ? "—"
              : !change
                ? ""
                : change.total === 0
                  ? "none where read"
                  : change.labels.join(", ") +
                    (change.total > change.labels.length
                      ? ` and ${fmt(change.total - change.labels.length)} more`
                      : "");
        } else {
          const closest = this.closestTip(tip, order);
          what =
            closest === null
              ? "—"
              : `${this.shortName(closest)}: ${fmt(tree.events[tip][closest])} ${tree.events[tip][closest] === 1 ? "difference" : "differences"}`;
        }
        tr.appendChild(el("td", "", what));
        body.push(tr);
      }
    }
    const thead = this.treeTable.querySelector("thead");
    const tbody = this.treeTable.querySelector("tbody");
    thead.replaceChildren(head);
    tbody.replaceChildren(...body);
    this.markTreeRows();
    if (this.treeFind.value.trim()) this.findInTree(0, false);
  }

  // Find a sample: rows whose sample (or a sample merged into it) has the
  // text in its name; step moves to the next (1) or previous (-1) match.
  findInTree(step = 0, scroll = true) {
    const query = this.treeFind.value.trim().toLowerCase();
    const rows = [...this.treeTable.querySelectorAll("tbody tr[data-tip]")];
    for (const row of rows)
      row.classList.remove("abi-av-tree-match", "abi-av-tree-match-on");
    this.treeMatches = !query
      ? []
      : rows.filter((row) =>
          this.treeTipMembers(Number(row.dataset.tip)).some((member) =>
            this.tree.tips[member].name.toLowerCase().includes(query),
          ),
        );
    const count = this.treeMatches.length;
    if (!count) {
      this.treeMatchAt = -1;
      this.treeFound.textContent = query ? "none" : "";
      return;
    }
    this.treeMatchAt =
      step === 0 || this.treeMatchAt < 0
        ? 0
        : (this.treeMatchAt + step + count) % count;
    for (const row of this.treeMatches) row.classList.add("abi-av-tree-match");
    const row = this.treeMatches[this.treeMatchAt];
    row.classList.add("abi-av-tree-match-on");
    this.treeFound.textContent = `${fmt(this.treeMatchAt + 1)} of ${fmt(count)}`;
    if (!scroll) return;
    // Scroll the tab's own box, not the page.
    const box = row.getBoundingClientRect();
    const view = this.treeBody.getBoundingClientRect();
    if (box.top < view.top + 40 || box.bottom > view.bottom - 8)
      this.treeBody.scrollTop += box.top - view.top - view.height / 2;
  }

  groupLetter(index) {
    let text = "";
    let value = index;
    do {
      text = String.fromCharCode(65 + (value % 26)) + text;
      value = Math.floor(value / 26) - 1;
    } while (value >= 0);
    return text;
  }

  // The nearest other tip (by distance, among those compared), or null.
  closestTip(tip, among) {
    const tree = this.tree;
    let best = null;
    let bestValue = Infinity;
    for (const other of among) {
      if (other === tip || tree.compared[tip][other] < tree.min_shared)
        continue;
      // Identical ones are listed as such: the closest is another.
      if (this.treeGroupOf(tip).includes(other)) continue;
      const value = tree.events[tip][other] / tree.compared[tip][other];
      if (value < bestValue) {
        best = other;
        bestValue = value;
      }
    }
    return best;
  }

  // Each row's middle, down from the figure's top (they scroll together).
  treeRowCentres(rows) {
    const top = this.treeFigure.getBoundingClientRect().top;
    return rows.map((row) => {
      const box = row.getBoundingClientRect();
      return box.top - top + box.height / 2;
    });
  }

  // The tree as SVG, its tips level with the table's rows.
  drawTreeFigure() {
    if (!this.tree || !this.treeShown) return;
    const { rooted, tips, depth } = this.treeShown;
    const rows = [...this.treeTable.querySelectorAll("tbody tr")];
    if (!rooted || !rows.length || !rows[0].offsetHeight) return;
    const p = this.palette;
    const ys = this.treeRowCentres(rows);
    const height =
      this.treeTable.getBoundingClientRect().bottom -
      this.treeFigure.getBoundingClientRect().top +
      34;
    // The tree takes the room the table leaves: most of it beside the names,
    // about half beside the groups or the matrix (which scroll sideways).
    const room = this.treeBody.clientWidth || 800;
    const branch =
      prefs.treeBeside === "names"
        ? clamp(room - this.treeTable.offsetWidth - 60, 260, 1200)
        : Math.max(
            260,
            Math.floor(room * (this.treeModalOpen ? 0.55 : 0.45)) - 30,
          );
    const pad = 14;
    const scale = depth > 0 ? branch / depth : 0;
    const x = (value) => pad + value * scale;
    const yOf = (node) => {
      if (!node.children.length) return ys[node.y] ?? 0;
      const first = node.children[0];
      const last = node.children[node.children.length - 1];
      return (yOf(first) + yOf(last)) / 2;
    };
    const lines = [];
    const labels = [];
    const draw = (node) => {
      const y = yOf(node);
      if (node.children.length) {
        const ya = yOf(node.children[0]);
        const yb = yOf(node.children[node.children.length - 1]);
        lines.push(
          `M${x(node.x).toFixed(1)} ${ya.toFixed(1)}V${yb.toFixed(1)}`,
        );
        for (const child of node.children) {
          const yc = yOf(child);
          lines.push(
            `M${x(node.x).toFixed(1)} ${yc.toFixed(1)}H${x(child.x).toFixed(1)}`,
          );
          draw(child);
        }
        if (
          node.support !== null &&
          node.support !== undefined &&
          node.support >= 50
        )
          labels.push(
            `<text class="abi-av-tree-boot" x="${(x(node.x) - 3).toFixed(1)}" y="${(y - 4).toFixed(1)}" text-anchor="end">${node.support}</text>`,
          );
      }
    };
    draw(rooted);
    // A short stem for the root.
    const rootY = yOf(rooted);
    lines.push(`M${(pad - 8).toFixed(1)} ${rootY.toFixed(1)}H${pad}`);
    const leaders = tips
      .map(
        (node) =>
          `M${(x(node.x) + 3).toFixed(1)} ${ys[node.y].toFixed(1)}H${pad + branch + 6}`,
      )
      .join("");
    // Scale bar: a round share of difference about 50 px long.
    let bar = "";
    if (scale > 0) {
      const target = 50 / scale;
      const steps = [
        0.0001, 0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2,
        0.5,
      ];
      const step = steps.find((value) => value >= target) || 1;
      const yb = height - 14;
      const xb = pad + step * scale;
      const percent = step * 100;
      bar = `<path class="abi-av-tree-bar" d="M${pad} ${yb}H${xb.toFixed(1)}M${pad} ${yb - 4}V${yb + 4}M${xb.toFixed(1)} ${yb - 4}V${yb + 4}"/><text class="abi-av-tree-scale" x="${(xb + 6).toFixed(1)}" y="${yb + 4}">${percent < 0.1 ? percent.toFixed(2) : percent < 1 ? percent.toFixed(1) : percent.toFixed(0)}% different</text>`;
    }
    const width = pad + branch + 10;
    const svg = `<svg xmlns="http://www.w3.org/2000/svg" class="abi-av-tree-svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="Neighbour-joining tree of the samples"><path class="abi-av-tree-leader" d="${leaders}"/><path class="abi-av-tree-lines" d="${lines.join("")}"/>${labels.join("")}${bar}</svg>`;
    this.treeFigure.innerHTML = svg;
    this.treeFigure.style.color = p.text;
  }

  renderTreeDetail() {
    const tree = this.tree;
    const pick = this.treePick;
    const detail = this.treeDetail;
    detail.replaceChildren();
    if (!pick) {
      detail.textContent =
        "Pick a sample, or a cell of the matrix, to compare two.";
      return;
    }
    if (pick.pair) {
      const [a, b] = pick.pair;
      detail.append(
        el(
          "span",
          "",
          `${this.shortName(a)} and ${this.shortName(b)}: ${this.pairText(a, b)}`,
        ),
      );
      const column = tree.first[a][b];
      if (column >= 0 && tree.compared[a][b] >= tree.min_shared) {
        const go = el(
          "button",
          "abi-tv-btn abi-av-tree-go",
          `First difference: ${this.positionText(column, column)}`,
        );
        go.type = "button";
        go.dataset.column = String(column);
        detail.append(" ", go);
      }
      return;
    }
    const tip = pick.tip;
    const item = tree.tips[tip];
    const parts = [item.name];
    if (item.about) parts.push(item.about);
    if (item.span) {
      const first =
        this.positions[item.span[0]] ?? this.neighbourPosition(item.span[0], 1);
      const last =
        this.positions[item.span[1]] ??
        this.neighbourPosition(item.span[1], -1);
      if (first !== null && last !== null)
        parts.push(`covers ${fmt(first)}–${fmt(last)}`);
    }
    const group = this.treeGroupOf(tip).filter((other) => other !== tip);
    if (group.length)
      parts.push(
        `identical to ${group.map((other) => this.shortName(other)).join(", ")} where read`,
      );
    const among = tree.members.filter(
      (other) => other !== tip && !group.includes(other),
    );
    const closest = this.closestTip(tip, among);
    if (closest !== null)
      parts.push(
        `next closest: ${this.shortName(closest)}, ${this.pairText(tip, closest)}`,
      );
    const left = tree.left_out.find((entry) => entry.tip === tip);
    if (left) parts.push(`left out of the tree: ${left.why}`);
    detail.textContent = parts.join(" · ");
  }

  // Rows and tips of the picked or pointed-at read's sample.
  markTreeRows() {
    if (!this.tree || !this.treeOrder) return;
    const tree = this.tree;
    const pickedSample =
      this.selectedRow === null ? null : this.sampleOfRow[this.selectedRow];
    const pointedSample =
      this.hoverRow === null ? null : this.sampleOfRow[this.hoverRow];
    const pickedTips = new Set();
    if (this.treePick?.tip !== undefined) pickedTips.add(this.treePick.tip);
    if (this.treePick?.pair)
      for (const tip of this.treePick.pair) pickedTips.add(tip);
    for (const tr of this.treeTable.querySelectorAll("tbody tr[data-tip]")) {
      const tip = Number(tr.dataset.tip);
      const samples = this.treeTipMembers(tip).map(
        (member) => tree.tips[member].sample,
      );
      tr.classList.toggle(
        "abi-av-row-picked",
        pickedTips.has(tip) ||
          (pickedTips.size === 0 && samples.includes(pickedSample)),
      );
      tr.classList.toggle(
        "abi-av-row-pointed",
        pointedSample !== null && samples.includes(pointedSample),
      );
    }
    for (const td of this.treeTable.querySelectorAll("td[data-pair]")) {
      const [a, b] = td.dataset.pair.split(",").map(Number);
      const pair = this.treePick?.pair;
      td.classList.toggle(
        "abi-av-current",
        Boolean(pair && pair[0] === a && pair[1] === b),
      );
    }
  }

  pickTreeTip(tip) {
    this.treePick = { tip };
    const samples = this.treeTipMembers(tip)
      .map((member) => this.tree.tips[member].sample)
      .filter((sample) => sample !== null && sample !== undefined);
    const first = samples
      .flatMap((sample) => this.samples[sample]?.rows || [])
      .find((index) => this.isShown(index));
    if (first !== undefined) this.selectRow(first, true);
    this.renderTreeDetail();
    this.markTreeRows();
  }

  pointTreeTip(tip) {
    const samples =
      tip === null
        ? null
        : new Set(
            this.treeTipMembers(tip)
              .map((member) => this.tree.tips[member].sample)
              .filter((sample) => sample !== null && sample !== undefined),
          );
    this.hoverSamples = samples && samples.size ? samples : null;
    this.requestDraw();
  }

  // ---- reads into samples, and the Samples tab over the whole window -------------

  // By sample name or each read: shown where the page can switch it, and only
  // when some name is shared by more than one read (otherwise both are one).
  renderGrouping() {
    const grouping = this.data && this.data.grouping;
    const shown = Boolean(
      this.data &&
      this.data.grouping_switch &&
      grouping &&
      (grouping.shared_names > 0 || grouping.by === "read"),
    );
    for (const group of this.groupingSwitches) {
      group.hidden = !shown;
      if (!shown) continue;
      group.title = `${fmt(grouping.shared_names)} sample${grouping.shared_names === 1 ? " has" : "s have"} more than one read (the sample name less a primer label, such as _LCO1490 or -F)`;
      for (const button of group.querySelectorAll("[data-grouping]"))
        button.setAttribute(
          "aria-pressed",
          String(button.dataset.grouping === grouping.by),
        );
    }
  }

  requestGrouping(by) {
    const grouping = this.data && this.data.grouping;
    if (!this.setTrigger || !grouping || grouping.by === by) return;
    for (const group of this.groupingSwitches)
      for (const button of group.querySelectorAll("[data-grouping]"))
        button.setAttribute(
          "aria-pressed",
          String(button.dataset.grouping === by),
        );
    this.feedback(
      by === "read"
        ? "Each read on its own…"
        : "Grouping reads by sample name…",
    );
    this.setTrigger("grouping", { by });
  }

  treeModalText() {
    const samples = this.tree
      ? this.tree.tips.filter((tip) => tip.kind === "sample").length
      : 0;
    return `${this.data.title || "Alignment"} · Samples · ${fmt(samples)}`;
  }

  // Over the whole page, Streamlit's header too: the tab moves to the end of
  // the document while it is open, taking the theme's colours along.
  openTreeModal() {
    if (!this.tree || this.treeModalOpen) return;
    this.treeModalOpen = true;
    const style = getComputedStyle(this.root);
    for (let index = 0; index < style.length; index += 1) {
      const name = style[index];
      if (name.startsWith("--st-"))
        this.treeModal.style.setProperty(name, style.getPropertyValue(name));
    }
    this.treeHome = {
      parent: this.treeEl.parentNode,
      next: this.treeEl.nextSibling,
    };
    document.body.appendChild(this.treeModal);
    this.treeModalSlot.appendChild(this.treeEl);
    this.treeEl.classList.add("abi-av-tree-expanded");
    this.treeModalTitle.textContent = this.treeModalText();
    this.treeModal.hidden = false;
    requestAnimationFrame(() => this.drawTreeFigure());
    this.treeModalClose.focus({ preventScroll: true });
  }

  closeTreeModal() {
    if (!this.treeModalOpen) return;
    this.treeModalOpen = false;
    this.treeModal.hidden = true;
    const home = this.treeHome;
    if (home && home.parent)
      home.parent.insertBefore(
        this.treeEl,
        home.next && home.next.parentNode === home.parent ? home.next : null,
      );
    this.treeEl.classList.remove("abi-av-tree-expanded");
    this.root.appendChild(this.treeModal);
    requestAnimationFrame(() => this.drawTreeFigure());
    if (this.treeEl.isConnected && !this.treeEl.hidden)
      this.treeExpandBtn.focus({ preventScroll: true });
  }

  // ---- the Samples tab's downloads ----------------------------------------------

  // ---- export ---------------------------------------------------------------

  // Draw with the export's choices in place of the screen's, then put the
  // screen's back. paint runs at once (no frames in between).
  withExportState(state, paint) {
    const saved = {
      offset: this.offset,
      panes: this.panes,
      scrollY: this.scrollY,
      hiddenRows: this.hiddenRows,
      selected: this.selected,
      current: this.current,
      orderItem: this.orderItem,
      selectedRow: this.selectedRow,
      hoverRow: this.hoverRow,
      hoverSample: this.hoverSample,
      hoverSamples: this.hoverSamples,
      setTrigger: this.setTrigger,
      palette: this.palette,
      laneCount: this.laneCount,
      traces: prefs.traces,
      translation: prefs.translation,
      sampleProtein: prefs.sampleProtein,
    };
    try {
      this.offset = state.offset ?? this.offset;
      this.panes = false;
      this.scrollY = 0;
      this.hiddenRows = state.hiddenRows;
      this.selected = state.selected;
      this.current = -1;
      this.orderItem = null;
      this.selectedRow = null;
      this.hoverRow = null;
      this.hoverSample = null;
      this.hoverSamples = null;
      this.setTrigger = null;
      this.palette = state.palette;
      this.laneCount = state.features ? saved.laneCount : 0;
      prefs.traces = state.traces;
      prefs.translation = state.translation;
      prefs.sampleProtein = state.translation && saved.sampleProtein;
      return paint();
    } finally {
      this.offset = saved.offset;
      this.panes = saved.panes;
      this.scrollY = saved.scrollY;
      this.hiddenRows = saved.hiddenRows;
      this.selected = saved.selected;
      this.current = saved.current;
      this.orderItem = saved.orderItem;
      this.selectedRow = saved.selectedRow;
      this.hoverRow = saved.hoverRow;
      this.hoverSample = saved.hoverSample;
      this.hoverSamples = saved.hoverSamples;
      this.setTrigger = saved.setTrigger;
      this.palette = saved.palette;
      this.laneCount = saved.laneCount;
      prefs.traces = saved.traces;
      prefs.translation = saved.translation;
      prefs.sampleProtein = saved.sampleProtein;
    }
  }

  // The Export view panel: what to export, how, and a preview. It draws the
  // bases view (also from Whole alignment), through paintBases.
  openExport() {
    const data = this.data;
    if (!data || this.exportPanel) return;
    this.closeMenu();
    const length = data.length;
    const cw = this.colWidth();
    const shownFirst = clamp(Math.floor(this.offset), 0, length - 1);
    const shownLast = clamp(
      Math.ceil(this.offset + this.visibleColumns()) - 1,
      shownFirst,
      length - 1,
    );
    const whole = prefs.zoom === "whole";
    const picked = this.selectedRow;
    const pickedSample =
      picked !== null && this.samples.length > 1
        ? this.sampleOfRow[picked]
        : null;
    const sampleName =
      pickedSample === null ? "" : this.samples[pickedSample].name;
    const hasTraces = this.rows.some((row) => row.traceData);
    const hasTranslation =
      this.codingLanes.length > 0 ||
      this.frameLanes.length > 0 ||
      this.readFrames.length > 0 ||
      this.sampleFrames.length > 0;
    const column = this.selected;
    const known = this.positions.filter((position) => position !== null);
    const noun = this.reference ? "reference" : "consensus";
    const covered = known.length
      ? `${noun} ${fmt(Math.min(...known))}–${fmt(Math.max(...known))}`
      : "";
    const shownReads = this.shownCount();
    const sampleReads =
      pickedSample === null
        ? 0
        : this.samples[pickedSample].rows.filter((index) => this.isShown(index))
            .length;
    const spec = [
      {
        key: "what",
        label: "What",
        type: "choice",
        choices: [
          {
            value: "shown",
            label: "The bases shown",
            note: this.positionText(shownFirst, shownLast),
            hidden: () => whole,
          },
          { value: "range", label: "A range" },
          {
            value: "all",
            label: "The whole alignment",
            note: `${fmt(length)} columns`,
          },
        ],
      },
      {
        type: "range",
        label: "Range",
        unit: `${noun} positions${covered ? ` (${covered.replace(`${noun} `, "")})` : ""}`,
        showIf: (options) => options.what === "range",
      },
      {
        key: "reads",
        label: "Reads",
        type: "choice",
        choices: [
          {
            value: "all",
            label: "All shown",
            note: `${shownReads} read${shownReads === 1 ? "" : "s"}`,
          },
          {
            value: "sample",
            label: "The picked read's sample",
            note: `${sampleName}, ${sampleReads} read${sampleReads === 1 ? "" : "s"}`,
            hidden: () => pickedSample === null || !sampleReads,
          },
        ],
      },
      {
        key: "perRow",
        label: "Columns per row",
        type: "choice",
        choices: [
          { value: "60", label: "60" },
          { value: "100", label: "100" },
          { value: "150", label: "150" },
          { value: "one", label: "All in one row" },
        ],
      },
      {
        key: "include",
        label: "Include",
        type: "checks",
        choices: [
          { value: "title", label: "The alignment's name and positions" },
          { value: "names", label: "Read names" },
          { value: "traces", label: "Traces", hidden: () => !hasTraces },
          {
            value: "features",
            label: "Features",
            hidden: () => !this.laneCount,
          },
          {
            value: "translation",
            label: "Translation",
            hidden: () => !hasTranslation,
          },
          {
            value: "highlight",
            label: "The selected column, highlighted",
            hidden: () => column === null,
          },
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
    const startAt = (index) =>
      this.positions[index] ?? this.neighbourPosition(index, 1);
    const options = {
      what: whole ? "all" : "shown",
      from: String(startAt(shownFirst) ?? ""),
      to: String(
        this.positions[shownLast] ??
          this.neighbourPosition(shownLast, -1) ??
          "",
      ),
      reads: "all",
      perRow: "100",
      title: true,
      names: true,
      traces: prefs.traces,
      features: true,
      translation: prefs.translation,
      highlight: true,
      background: "white",
      format: "png",
    };
    const build = (o) => {
      let a;
      let b;
      if (o.what === "all") [a, b] = [0, length - 1];
      else if (o.what === "range") {
        const from = Number(o.from);
        const to = Number(o.to);
        if (
          !Number.isInteger(from) ||
          !Number.isInteger(to) ||
          !o.from ||
          !o.to
        )
          return { error: `Type the first and last ${noun} position.` };
        const low = Math.min(from, to);
        const high = Math.max(from, to);
        a = this.positions.findIndex(
          (position) =>
            position !== null && position >= low && position <= high,
        );
        if (a < 0)
          return {
            error: `No column is at ${noun} ${fmt(low)}–${fmt(high)}${covered ? `: the alignment covers ${covered}` : ""}.`,
          };
        b = a;
        for (let index = a; index < length; index += 1) {
          const position = this.positions[index];
          if (position !== null && position >= low && position <= high)
            b = index;
        }
      } else [a, b] = [shownFirst, shownLast];

      const hiddenRows = new Set(this.hiddenRows);
      if (o.reads === "sample" && pickedSample !== null)
        this.rows.forEach((_row, index) => {
          if (this.sampleOfRow[index] !== pickedSample) hiddenRows.add(index);
        });
      if (hiddenRows.size >= this.rows.length)
        return { error: "No reads to show." };

      const count = b - a + 1;
      const perRow =
        o.perRow === "one" ? count : Math.min(count, Number(o.perRow) || 100);
      const blocks = Math.ceil(count / perRow);
      const palette =
        o.background === "screen" ? this.palette : this.whitePalette();
      const state = {
        hiddenRows,
        selected: o.highlight ? column : null,
        palette,
        features: o.features,
        traces: o.traces && hasTraces,
        translation: o.translation && hasTranslation,
      };
      const blockHeight = this.withExportState(
        state,
        () => this.layout().content,
      );
      const names = o.names;
      const gutter = names ? GUTTER : 0;
      // Room past the last column for a position number at the edge.
      const edge = 14;
      const pad = 16;
      const blockGap = 18;
      let title = "";
      if (o.title) {
        title = `${data.title || "Alignment"} · ${this.positionText(a, b)}`;
        if (o.reads === "sample" && pickedSample !== null)
          title += ` · sample ${sampleName}`;
      }
      const titleFont = `600 13px ${palette.font}`;
      let titleWidth = 0;
      if (title) {
        figureProbe ||= document.createElement("canvas").getContext("2d");
        figureProbe.font = titleFont;
        titleWidth = Math.ceil(figureProbe.measureText(title).width);
      }
      const titleHeight = title ? 26 : 0;
      const width = pad * 2 + Math.max(gutter + perRow * cw + edge, titleWidth);
      const height =
        pad * 2 + titleHeight + blocks * blockHeight + (blocks - 1) * blockGap;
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
        for (let block = 0; block < blocks; block += 1) {
          const c0 = a + block * perRow;
          const c1 = Math.min(b, c0 + perRow - 1);
          const columns = (c1 - c0 + 1) * cw;
          ctx.save();
          ctx.translate(
            pad - (names ? 0 : GUTTER),
            pad + titleHeight + block * (blockHeight + blockGap),
          );
          ctx.beginPath();
          ctx.rect(
            names ? 0 : GUTTER - edge,
            0,
            gutter + columns + edge * (names ? 1 : 2),
            blockHeight,
          );
          ctx.clip();
          this.withExportState({ ...state, offset: c0 }, () =>
            this.paintBases(ctx, GUTTER + columns + edge, [c0, c1], {
              gutter: names,
              edge: names ? 0 : edge,
            }),
          );
          ctx.restore();
        }
      };
      const stem = figureFileStem(data.title, "alignment");
      const where = this.positionText(a, b)
        .replace(/^(consensus |between |column )/, "")
        .replaceAll(",", "")
        .replace("–", "-")
        .replace(" and ", "-");
      return {
        figure: { width, height, paint },
        name: `${stem} ${where}`,
        note: blocks > 1 ? `${blocks} rows` : "",
      };
    };
    this.exportPanel = new FigureExportPanel({
      host: this.root,
      title: "Export view",
      spec,
      options,
      build,
      prefsKey: "alignment",
      remember: [
        "perRow",
        "title",
        "names",
        "traces",
        "features",
        "translation",
        "highlight",
        "background",
        "format",
      ],
    });
    this.exportPanel.onClose = () => {
      this.exportPanel = null;
      this.exportBtn.focus({ preventScroll: true });
    };
  }

  treeFileStem() {
    const title = String(this.data.title || "alignment").trim() || "alignment";
    return title.replace(/[^\w .-]+/g, "_").slice(0, 80);
  }

  saveFile(name, text, type) {
    const url = URL.createObjectURL(new Blob([text], { type }));
    const link = el("a");
    link.href = url;
    link.download = name;
    document.body.appendChild(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }

  // The files are for other programs: every sample in the tree, by its full
  // name, so they match a sample sheet. Identical samples sit on zero-length
  // branches from one node (the "Each" tree), whatever the view shows.
  exportTree() {
    const variant = this.tree.each;
    const rooted = this.rootedTree(variant);
    if (rooted) this.layoutTree(rooted);
    return { rooted, variant };
  }

  newick() {
    const { rooted, variant } = this.exportTree();
    if (!rooted) return "";
    const name = (node) => {
      const text = this.tree.tips[variant.tips[node.node]].name;
      return /^[\w.-]+$/.test(text) ? text : `'${text.replaceAll("'", "''")}'`;
    };
    const write = (node) => {
      const length = `:${Number(node.len.toFixed(6))}`;
      if (!node.children.length) return `${name(node)}${length}`;
      const support =
        node.support !== null && node.support !== undefined
          ? String(node.support)
          : "";
      return `(${node.children.map(write).join(",")})${support}${node === rooted ? "" : length}`;
    };
    return `${write(rooted)};\n`;
  }

  matrixCsv() {
    const tree = this.tree;
    const { rooted, variant } = this.exportTree();
    const tips = [];
    const walk = (node) => {
      if (!node.children.length) tips.push(variant.tips[node.node]);
      else node.children.forEach(walk);
    };
    if (rooted) walk(rooted);
    // In the tree's order, then those left out of it (blank where a pair
    // shares too few bases to compare).
    const order = [...tips, ...tree.left_out.map((item) => item.tip)];
    const quote = (text) =>
      /[",\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
    const lines = [
      ["", ...order.map((tip) => tree.tips[tip].name)].map(quote).join(","),
    ];
    for (const tip of order)
      lines.push(
        [
          quote(tree.tips[tip].name),
          ...order.map((other) => {
            if (tip === other)
              return prefs.treeValues === "differences" ? "0" : "100";
            const compared = tree.compared[tip][other];
            if (compared < tree.min_shared) return "";
            const events = tree.events[tip][other];
            return prefs.treeValues === "differences"
              ? String(events)
              : (((compared - events) / compared) * 100).toFixed(3);
          }),
        ].join(","),
      );
    return `${lines.join("\n")}\n`;
  }

  // The figure with its labels, for a paper or slide: dark ink whatever the
  // theme, cropped to the tree.
  treeSvg() {
    const svg = this.treeFigure.querySelector("svg");
    if (!svg) return null;
    const clone = svg.cloneNode(true);
    const ink = "#1f2328";
    const font = this.palette.font || "sans-serif";
    for (const node of clone.querySelectorAll("path")) {
      node.setAttribute("fill", "none");
      node.setAttribute("stroke", ink);
      node.setAttribute(
        "stroke-width",
        node.classList.contains("abi-av-tree-lines") ? "1.5" : "1",
      );
      if (node.classList.contains("abi-av-tree-leader")) {
        node.setAttribute("stroke-dasharray", "1 3");
        node.setAttribute("stroke-opacity", "0.5");
      }
    }
    for (const node of clone.querySelectorAll("text")) {
      node.setAttribute("fill", ink);
      node.setAttribute("font-family", font);
      node.setAttribute("font-size", "10");
    }
    // Tip labels, from the table's rows.
    const rows = [...this.treeTable.querySelectorAll("tbody tr")];
    const ys = this.treeRowCentres(rows);
    const x = Number(clone.getAttribute("width"));
    let widest = 0;
    rows.forEach((row, index) => {
      const tip = Number(row.dataset.tip);
      const label = this.treeTipName(tip);
      widest = Math.max(widest, label.length);
      const text = document.createElementNS(
        "http://www.w3.org/2000/svg",
        "text",
      );
      text.setAttribute("x", String(x));
      text.setAttribute("y", String((ys[index] + 4).toFixed(1)));
      text.setAttribute("fill", ink);
      text.setAttribute("font-family", font);
      text.setAttribute("font-size", "12");
      if (this.tree.tips[tip].kind === "reference")
        text.setAttribute("font-style", "italic");
      text.textContent = label;
      clone.appendChild(text);
    });
    // Crop the room the table's header takes above the first tip.
    const top = Math.max(0, Math.floor(Math.min(...ys) - 18));
    const height = Number(clone.getAttribute("height")) - top;
    const width = x + Math.ceil(widest * 7.2) + 12;
    clone.setAttribute("width", String(width));
    clone.setAttribute("height", String(Math.ceil(height)));
    clone.setAttribute("viewBox", `0 ${top} ${width} ${Math.ceil(height)}`);
    clone.removeAttribute("class");
    return new XMLSerializer().serializeToString(clone);
  }

  downloadTree(kind) {
    if (!this.tree || !this.treeShown?.rooted) return;
    const stem = this.treeFileStem();
    if (kind === "newick")
      this.saveFile(`${stem} tree.nwk`, this.newick(), "text/plain");
    else if (kind === "csv")
      this.saveFile(
        `${stem} ${prefs.treeValues === "differences" ? "differences" : "identity"}.csv`,
        this.matrixCsv(),
        "text/csv",
      );
    else if (kind === "svg") {
      const svg = this.treeSvg();
      if (svg) this.saveFile(`${stem} tree.svg`, svg, "image/svg+xml");
    }
  }

  // ---- alleles by sample --------------------------------------------------------

  // The site (a disagreement widened to whole codons) holding these columns.
  siteAt(start, end = start) {
    const index = this.sites.findIndex(
      (site) => site.start <= end && site.end >= start,
    );
    return index >= 0 ? index : null;
  }

  // What each sample has over columns no site covers: bases only, from its
  // reads, merged where they agree (``?`` past a read's end).
  columnAlleles(start, end) {
    const reference = this.reference
      ? this.reference.slice(start, end + 1)
      : null;
    return this.samples.map((sample) => {
      const reads = [];
      for (const index of sample.rows) {
        const row = this.rows[index];
        let text = "";
        let q = null;
        let covered = false;
        for (let column = start; column <= end; column += 1) {
          const base = row.bases[column];
          if (base === " ") {
            text += "?";
            continue;
          }
          covered = true;
          text += base;
          const quality = row.qual[column];
          if (quality !== 255) q = q === null ? quality : Math.min(q, quality);
        }
        if (covered) reads.push([index, text, q]);
      }
      const allele = {
        state: "none",
        bases: null,
        q: null,
        strands: [],
        reads,
      };
      if (!reads.length) return allele;
      const whole = reads.filter((read) => !read[1].includes("?"));
      const pool = whole.length ? whole : reads;
      let merged = pool[0][1].split("");
      for (const [, text] of pool.slice(1)) {
        for (let k = 0; merged && k < text.length; k += 1) {
          if (text[k] === "?") continue;
          if (merged[k] === "?") merged[k] = text[k];
          else if (merged[k] !== text[k]) merged = null;
        }
      }
      if (!merged) {
        const best = pool.reduce((a, b) =>
          (b[2] ?? -1) > (a[2] ?? -1) ? b : a,
        );
        return { ...allele, state: "conflict", bases: best[1] };
      }
      const text = merged.join("");
      const qualities = pool.map((read) => read[2]).filter((q) => q !== null);
      return {
        ...allele,
        bases: text,
        q: qualities.length ? Math.max(...qualities) : null,
        strands: [...new Set(pool.map((read) => this.rows[read[0]].strand))],
        state: text.includes("?")
          ? "partial"
          : reference === null
            ? "call"
            : text === reference
              ? "same"
              : "differs",
      };
    });
  }

  alleleCode(allele) {
    if (allele.state === "none") return "–";
    if (allele.codon) return allele.codon.replaceAll("-", "–");
    return (allele.bases || "").replaceAll("-", "–").replaceAll("?", "·");
  }

  strandArrows(strands) {
    const forward = strands.includes("forward") ? "→" : "";
    const reverse = strands.includes("reverse_complement") ? "←" : "";
    return forward + reverse;
  }

  // Each read's call, for a sample whose reads disagree or a tooltip.
  readsText(allele) {
    return allele.reads
      .map(([index, text, q]) => {
        const row = this.rows[index];
        const arrow = row.strand === "forward" ? "→" : "←";
        return `${arrow} ${row.source}: ${text.replaceAll("-", "–").replaceAll("?", "·")}${q === null ? "" : ` Q${q}`}`;
      })
      .join("\n");
  }

  // Shows what every sample has at the selected column; false when hidden.
  renderAlleles(start, end) {
    const panel = this.allelesEl;
    if (start === null || this.samples.length < 2) {
      panel.hidden = true;
      panel.replaceChildren();
      return false;
    }
    const siteIndex = this.siteAt(start, end);
    const site = siteIndex === null ? null : this.sites[siteIndex];
    const from = site ? site.start : start;
    const to = site ? site.end : end;
    const alleles = site ? site.alleles : this.columnAlleles(from, to);
    const reference = site?.reference || null;

    const groups = new Map();
    alleles.forEach((allele, sampleIndex) => {
      const key =
        allele.state === "none" || allele.state === "conflict"
          ? allele.state
          : `${allele.state}|${allele.bases}`;
      if (!groups.has(key)) groups.set(key, { allele, samples: [] });
      groups.get(key).samples.push(sampleIndex);
    });
    const rank = (group) =>
      group.allele.state === "same"
        ? 0
        : group.allele.state === "none"
          ? 3
          : group.allele.state === "conflict"
            ? 2
            : 1;
    const ordered = [...groups.values()].sort(
      (a, b) => rank(a) - rank(b) || b.samples.length - a.samples.length,
    );
    const distinct = ordered.filter(
      (group) => !["none", "conflict", "partial"].includes(group.allele.state),
    ).length;

    const head = el("div", "abi-av-alleles-head");
    const where = this.positionText(from, to);
    head.appendChild(
      el(
        "span",
        "abi-av-strong",
        `Alleles at ${/^\d/.test(where) ? `reference ${where}` : where}`,
      ),
    );
    const facts = [];
    if (site?.feature)
      facts.push(
        `${site.feature} codon${site.codons.length > 1 ? "s" : ""} ${site.codons.map(fmt).join("–")}`,
      );
    if (reference)
      facts.push(
        `reference ${reference.codon || reference.bases.replaceAll("-", "–")}${reference.aa ? ` (${reference.aa})` : ""}`,
      );
    else if (this.reference && !site)
      facts.push(
        `reference ${this.reference.slice(from, to + 1).replaceAll("-", "–")}`,
      );
    facts.push(
      `${distinct} allele${distinct === 1 ? "" : "s"} in ${this.samples.length} samples`,
    );
    head.appendChild(el("span", "abi-av-sub", ` · ${facts.join(" · ")}`));

    const list = el("div", "abi-av-allele-list");
    for (const group of ordered) {
      const { allele } = group;
      const line = el("div", `abi-av-allele abi-av-al-${allele.state}`);
      const code = el("span", "abi-av-allele-code", this.alleleCode(allele));
      const what = el("span", "abi-av-allele-what");
      if (allele.state === "none") what.textContent = "not covered";
      else if (allele.state === "conflict") what.textContent = "reads disagree";
      else {
        const bits = [];
        if (allele.aa) bits.push(allele.aa);
        if (allele.change) bits.push(allele.change);
        else if (allele.state === "same") bits.push("as reference");
        if (allele.outcome && allele.outcome !== allele.change)
          bits.push(`protein ${allele.outcome}`);
        if (allele.state === "partial") bits.push("reads stop inside");
        what.textContent = bits.join(" · ");
      }
      const who = el("span", "abi-av-allele-who");
      for (const sampleIndex of group.samples) {
        const sample = this.samples[sampleIndex];
        const own = alleles[sampleIndex];
        const chip = el("span", "abi-av-sample");
        chip.textContent = sample.name;
        const arrows = this.strandArrows(own.strands || []);
        if (arrows) chip.appendChild(el("span", "abi-av-sub", ` ${arrows}`));
        if (own.state === "conflict") {
          chip.appendChild(
            el(
              "span",
              "abi-av-sub",
              ` ${own.reads
                .map(
                  ([index, text, q]) =>
                    `${this.rows[index].strand === "forward" ? "→" : "←"} ${text.replaceAll("-", "–")}${q === null ? "" : ` Q${q}`}`,
                )
                .join(" / ")}`,
            ),
          );
        } else if (own.q !== null && own.q < this.lowQuality) {
          chip.appendChild(el("span", "abi-av-low", ` Q${own.q}`));
        }
        if (own.reads.length) chip.title = this.readsText(own);
        who.appendChild(chip);
      }
      line.append(
        code,
        what,
        el("span", "abi-av-allele-count", String(group.samples.length)),
        who,
      );
      list.appendChild(line);
    }
    panel.replaceChildren(head, list);
    panel.hidden = false;
    return true;
  }

  // One row per sample, one column per site: the allele table.
  renderMatrix() {
    if (this.samples.length < 2 || !this.sites.length) {
      this.samplesEl.hidden = true;
      this.matrixHead.replaceChildren();
      this.matrixBody.replaceChildren();
      return;
    }
    const multi = this.samples.filter((sample) => sample.rows.length > 1);
    const shown = this.sites
      .map((site, index) => index)
      .filter((index) => !prefs.varying || this.sites[index].varies);
    const hidden = this.sites.length - shown.length;
    this.samplesNote.textContent =
      `${this.samples.length} samples · ${shown.length} site${shown.length === 1 ? "" : "s"}` +
      (hidden
        ? ` (${hidden} more where every sample has the same allele)`
        : "") +
      (multi.length
        ? ` · reads with the same sample name are read together (${multi.length} sample${multi.length === 1 ? "" : "s"} with more than one read)`
        : "") +
      " · click a column to show it";
    const proteinColumns = this.sampleProteins.filter((protein) =>
      protein.groups.some((group) => group.samples.length),
    );
    const proteinOf = proteinColumns.map((protein) => {
      const bySample = new Map();
      for (const group of protein.groups)
        for (const index of group.samples) bySample.set(index, group);
      return bySample;
    });
    const head = el("tr");
    head.appendChild(el("th", "abi-av-matrix-name", "Sample"));
    for (const protein of proteinColumns) {
      const th = el("th", "abi-av-matrix-protein");
      th.appendChild(el("div", "", "Protein"));
      th.appendChild(el("div", "abi-av-sub", protein.name));
      head.appendChild(th);
    }
    if (!shown.length) {
      const th = el(
        "th",
        "abi-av-empty",
        "Every sample has the same allele at every site.",
      );
      head.appendChild(th);
    }
    shown.forEach((index) => {
      const site = this.sites[index];
      const th = el("th");
      th.dataset.site = String(index);
      th.tabIndex = 0;
      th.appendChild(
        el("div", "abi-av-num", this.positionText(site.start, site.end)),
      );
      const sub = [];
      if (site.feature && site.codons.length)
        sub.push(`codon ${site.codons.map(fmt).join("–")}`);
      if (site.reference)
        sub.push(
          `${site.reference.codon || site.reference.bases.replaceAll("-", "–")}${site.reference.aa ? ` ${site.reference.aa}` : ""}`,
        );
      if (sub.length) th.appendChild(el("div", "abi-av-sub", sub.join(" · ")));
      th.title = site.feature
        ? `${site.feature}: click to show these bases`
        : "Click to show these bases";
      head.appendChild(th);
    });
    this.matrixHead.replaceChildren(head);
    const body = this.samples.map((sample, sampleIndex) => {
      const tr = el("tr");
      tr.dataset.sample = String(sampleIndex);
      const name = el("th", "abi-av-matrix-name");
      name.scope = "row";
      name.textContent = sample.name;
      if (sample.rows.length > 1)
        name.appendChild(
          el("span", "abi-av-sub", ` ${sample.rows.length} reads`),
        );
      name.title = sample.rows
        .map((index) => this.rows[index].source)
        .join("\n");
      tr.appendChild(name);
      proteinColumns.forEach((protein, column) => {
        const group = proteinOf[column].get(sampleIndex);
        const td = el("td", "abi-av-matrix-protein");
        if (!group) {
          td.appendChild(el("span", "abi-av-sub", "not covered"));
        } else {
          td.appendChild(
            el(
              "span",
              `abi-tv-badge abi-tv-badge-${PROTEIN_PILL[group.status] || "neutral"}`,
              this.proteinLabel(group),
            ),
          );
          if (group.status !== "same")
            td.appendChild(el("div", "abi-av-code abi-av-sub", group.name));
        }
        tr.appendChild(td);
      });
      shown.forEach((index) => {
        const site = this.sites[index];
        const allele = site.alleles[sampleIndex];
        const td = el("td", `abi-av-cell abi-av-al-${allele.state}`);
        td.dataset.site = String(index);
        td.appendChild(el("div", "abi-av-code", this.alleleCode(allele)));
        const sub =
          allele.state === "conflict"
            ? "reads disagree"
            : allele.state === "none"
              ? ""
              : allele.aa ||
                allele.change ||
                (allele.state === "partial" ? "partial" : "");
        if (sub) td.appendChild(el("div", "abi-av-sub", sub));
        if (allele.q !== null && allele.q < this.lowQuality)
          td.classList.add("abi-av-al-lowq");
        const tip = [];
        if (allele.change) tip.push(allele.change);
        if (allele.outcome && allele.outcome !== allele.change)
          tip.push(`protein ${allele.outcome}`);
        if (allele.reads.length) tip.push(this.readsText(allele));
        if (tip.length) td.title = tip.join("\n");
        tr.appendChild(td);
      });
      return tr;
    });
    this.matrixBody.replaceChildren(...body);
    this.samplesEl.hidden = false;
    this.markMatrix();
  }

  markMatrix() {
    if (this.samplesEl.hidden) return;
    let column = this.selected;
    if (column === null && this.current >= 0)
      column = this.disagreements[this.current]?.start ?? null;
    const current = column === null ? null : this.siteAt(column);
    for (const cell of this.samplesEl.querySelectorAll("[data-site]"))
      cell.classList.toggle(
        "abi-av-current",
        current !== null && Number(cell.dataset.site) === current,
      );
  }

  goToSite(index) {
    const site = this.sites[index];
    if (!site) return;
    if (site.disagreements.length) this.goTo(site.disagreements[0]);
    else this.selectColumn(site.start);
  }

  // ---- base menu --------------------------------------------------------------

  // What read ``index`` has at ``column``: its call and quality, and the base
  // the Sequence Viewer would open (number is 1-based, as it shows them). A gap
  // opens at the base after it in the alignment's direction. Null outside the
  // read.
  readAt(index, column) {
    const row = this.rows[index];
    const cell = row?.bases[column];
    if (cell === undefined || cell === " ") return null;
    const gap = cell === "-";
    let query = row.queryIndex[column];
    if (query < 0) {
      for (let k = column + 1; k < row.queryIndex.length && query < 0; k += 1)
        query = row.queryIndex[k];
      for (let k = column - 1; k >= 0 && query < 0; k -= 1)
        query = row.queryIndex[k];
    }
    const strandIndex =
      row.read && query >= 0 ? row.read.kept[0] + query : null;
    const quality = row.qual[column] === 255 ? null : row.qual[column];
    return {
      row,
      index,
      gap,
      base: gap ? null : cell,
      quality,
      strandIndex,
      number: strandIndex === null ? null : strandIndex + 1,
    };
  }

  callText(info) {
    if (!info) return null;
    if (info.gap) return "a gap";
    return `${info.base}${info.quality === null ? "" : ` (Q${info.quality})`}`;
  }

  whereText(start, end = start) {
    const where = this.positionText(start, end);
    return /^\d/.test(where)
      ? `Reference ${where}`
      : where.charAt(0).toUpperCase() + where.slice(1);
  }

  strandOf(row) {
    return row.strand === "reverse_complement"
      ? "reverse_complement"
      : "forward";
  }

  // What a row is: a read, or (Compare assemblies) a sequence.
  rowNoun(count) {
    const noun = (this.data && this.data.row_noun) || "read";
    return count === 1 ? noun : `${noun}s`;
  }

  // What opening a row does, when the page says (Compare assemblies: "Open
  // this assembly"); otherwise null, and the read opens in the Sequence Viewer.
  openLabel(index) {
    const labels = this.data && this.data.open_labels;
    const row = this.rows[index];
    return labels && row && typeof labels[row.source] === "string"
      ? labels[row.source]
      : null;
  }

  requestOpen(index, column) {
    if (!this.setTrigger) return;
    const row = this.rows[index];
    const info = this.readAt(index, column);
    this.setTrigger("open_read", {
      source: row.source,
      strand: this.strandOf(row),
      index: info ? info.strandIndex : null,
      column,
      position: this.positions[column],
      where: this.whereText(column),
      call: this.callText(info),
    });
  }

  requestTrim(index, column, side) {
    const info = this.readAt(index, column);
    if (!this.setTrigger || !info || info.gap || info.strandIndex === null)
      return;
    this.setTrigger("trim_read", {
      source: info.row.source,
      strand: this.strandOf(info.row),
      index: info.strandIndex,
      side,
    });
    this.feedback(`Trimming ${info.row.label}…`);
  }

  feedback(text) {
    clearTimeout(this.feedbackTimer);
    this.feedbackEl.textContent = text;
    this.feedbackTimer = setTimeout(() => {
      this.feedbackEl.textContent = "";
    }, 2500);
  }

  async copy(text, what) {
    const copied = await copyText(text);
    this.feedback(copied ? `Copied ${what}` : "Copy failed");
  }

  // The consensus AROUND columns either side, without gaps, and its span.
  consensusAround(column) {
    const first = Math.max(0, column - AROUND);
    const last = Math.min(this.data.length - 1, column + AROUND);
    const bases = this.data.consensus
      .slice(first, last + 1)
      .replace(/[\s-]/g, "");
    return { bases, span: this.positionText(first, last) };
  }

  // The reads at a column, for "open another read": each with the base it
  // would open, or disabled where the read does not reach.
  readChoices(column, skip = -1) {
    return this.rows
      .map((row, index) => ({ row, index, info: this.readAt(index, column) }))
      .filter(({ index }) => index !== skip)
      .map(({ row, index, info }) => ({
        label: row.label,
        index,
        note:
          info === null
            ? "doesn't reach here"
            : info.number === null
              ? (this.callText(info) ?? "")
              : `base ${fmt(info.number)} · ${info.gap ? "gap" : `${info.base}${info.quality === null ? "" : ` Q${info.quality}`}`}`,
        disabled: info === null,
      }));
  }

  // target: {kind: "read", row, column} | {kind: "column", column} |
  // {kind: "item", item, index}; plus showBases to offer a jump to the bases.
  openMenu(target, clientX, clientY, options = {}) {
    if (!this.data || !this.setTrigger) return;
    this.menuTarget = { target, clientX, clientY, options };
    const items = [];
    const head = el("div", "abi-tv-menu-head");
    const title = el("div", "abi-av-menu-title");
    const sub = el("div", "abi-av-menu-sub");
    head.append(title, sub);
    items.push(head);
    const close = () => {
      this.closeMenu();
      this.canvas.focus({ preventScroll: true });
    };
    const add = (label, note, action, flags = {}) => {
      const item = el("button", "abi-tv-menu-item");
      item.type = "button";
      item.setAttribute("role", "menuitem");
      item.disabled = Boolean(flags.disabled);
      if (flags.strong) item.classList.add("abi-av-strong");
      if (flags.indent) item.classList.add("abi-av-indent");
      if (flags.expanded !== undefined)
        item.setAttribute("aria-expanded", String(flags.expanded));
      item.append(el("span", "", label), el("span", "abi-tv-menu-note", note));
      item.addEventListener("click", () => {
        if (flags.keepOpen) {
          action();
          return;
        }
        close();
        action();
      });
      (flags.list || items).push(item);
      return item;
    };
    const rule = () => items.push(el("div", "abi-tv-menu-rule"));
    const heading = (text) =>
      items.push(el("div", "abi-av-menu-heading", text));
    const list = () => {
      const box = el("div", "abi-av-menu-list");
      items.push(box);
      return box;
    };
    const fill = (box, choices, column, indent) => {
      const nodes = [];
      for (const choice of choices)
        add(
          choice.label,
          choice.note,
          () => this.requestOpen(choice.index, column),
          { disabled: choice.disabled, indent, list: nodes },
        );
      box.replaceChildren(...nodes);
    };

    let column;
    if (target.kind === "name" || target.kind === "sample") {
      this.fillRowMenu(target, { title, sub, add, rule });
    } else if (target.kind === "item") {
      const item = target.item;
      column = item.start;
      const kind = KIND[item.kind];
      title.append(
        el(
          "span",
          "",
          `${kind.label} · ${this.whereText(item.start, item.end)}`,
        ),
      );
      const reference = this.reference
        ? this.reference.slice(item.start, item.end + 1).replaceAll("-", "–")
        : "";
      const consensus = this.data.consensus
        .slice(item.start, item.end + 1)
        .replaceAll("-", "–")
        .trim();
      if (reference || consensus)
        title.append(
          el(
            "span",
            "abi-av-menu-call",
            reference ? `${reference} → ${consensus || "–"}` : consensus,
          ),
        );
      sub.textContent = this.cellsText(item.start, item.end, item.rows)
        .map(
          ({ row, bases, quality }) =>
            `${row.label} ${bases.replaceAll("-", "–")}${quality === null ? "" : ` (Q${quality})`}`,
        )
        .join(" · ");
      add("Show the bases", "Enter", () => this.goTo(target.index));
      rule();
      heading("Open in Sequence Viewer");
      const order = [
        ...item.rows,
        ...this.rows
          .map((_row, index) => index)
          .filter((i) => !item.rows.includes(i)),
      ];
      const byIndex = new Map(
        this.readChoices(column).map((choice) => [choice.index, choice]),
      );
      const choices = order.map((index) => byIndex.get(index));
      fill(list(), choices, column, false);
    } else if (target.kind === "read") {
      column = target.column;
      const info = this.readAt(target.row, column);
      const row = this.rows[target.row];
      const entry = this.disagreements.find(
        (candidate) => candidate.start <= column && candidate.end >= column,
      );
      title.append(
        el(
          "span",
          "",
          info.gap
            ? `${row.label} · gap`
            : info.number === null
              ? row.label
              : `${row.label} · base ${fmt(info.number)}`,
        ),
      );
      const call = el(
        "span",
        "abi-av-menu-call",
        info.gap
          ? "no base"
          : `${info.base}${info.quality === null ? "" : ` · Q${info.quality}`}`,
      );
      if (info.quality !== null && info.quality < this.lowQuality)
        call.classList.add("abi-av-menu-low");
      title.append(call);
      const referenceBase = this.reference ? this.reference[column] : null;
      sub.textContent = [
        this.whereText(column),
        referenceBase === null
          ? null
          : referenceBase === "-"
            ? "insertion"
            : referenceBase,
        entry ? KIND[entry.kind].label : null,
      ]
        .filter(Boolean)
        .join(" · ");
      if (options.showBases) {
        add("Show the bases", "Enter", () => {
          prefs.zoom = "bases";
          savePrefs();
          this.applyZoom();
          this.selectColumn(column);
          this.centreOn(column);
        });
        rule();
      }
      add(
        this.openLabel(target.row) || "Open in Sequence Viewer",
        info.number === null
          ? "O"
          : `${info.gap ? "near " : ""}base ${fmt(info.number)} · O`,
        () => this.requestOpen(target.row, column),
        { strong: true },
      );
      const others = this.readChoices(column, target.row);
      if (others.length) {
        const reach = others.filter((choice) => !choice.disabled).length;
        const expanded = Boolean(options.others);
        add(
          "Open another read here",
          `${reach} of ${others.length} ${expanded ? "▴" : "▾"}`,
          () =>
            this.openMenu(target, clientX, clientY, {
              ...options,
              others: !expanded,
              refocus: "others",
            }),
          { keepOpen: true, expanded },
        ).dataset.role = "others";
        if (expanded) fill(list(), others, column, true);
      }
      const read = row.read;
      if (read && info.strandIndex !== null) {
        rule();
        const k = info.strandIndex;
        const [keptStart, keptEnd] = read.kept;
        add(
          "Trim before this base",
          info.gap ? "no base here" : `keeps ${fmt(k + 1)}–${fmt(keptEnd)}`,
          () => this.requestTrim(target.row, column, "before"),
          { disabled: info.gap || k <= keptStart },
        );
        add(
          "Trim after this base",
          info.gap
            ? "no base here"
            : `keeps ${fmt(keptStart + 1)}–${fmt(k + 1)}`,
          () => this.requestTrim(target.row, column, "after"),
          { disabled: info.gap || k >= keptEnd - 1 },
        );
      }
    } else {
      column = target.column;
      const entry = this.disagreements.find(
        (candidate) => candidate.start <= column && candidate.end >= column,
      );
      title.append(el("span", "", this.whereText(column)));
      const referenceBase = this.reference ? this.reference[column] : null;
      const consensusBase = this.data.consensus[column];
      const call =
        referenceBase === null
          ? consensusBase.trim()
          : referenceBase === consensusBase
            ? referenceBase
            : `${referenceBase.replace("-", "–")} → ${consensusBase.replace("-", "–").trim() || "–"}`;
      if (call) title.append(el("span", "abi-av-menu-call", call));
      const choices = this.readChoices(column);
      const reach = choices.filter((choice) => !choice.disabled).length;
      sub.textContent = [
        `${reach} of ${choices.length} read${choices.length === 1 ? "" : "s"} cover this column`,
        entry ? KIND[entry.kind].label : null,
      ]
        .filter(Boolean)
        .join(" · ");
      if (options.showBases) {
        add("Show the bases", "Enter", () => {
          prefs.zoom = "bases";
          savePrefs();
          this.applyZoom();
          this.selectColumn(column);
          this.centreOn(column);
        });
        rule();
      }
      heading("Open in Sequence Viewer");
      fill(list(), choices, column, false);
    }

    if (column !== undefined) {
      rule();
      const position = this.positions[column];
      add(
        "Copy position",
        position === null ? this.positionText(column, column) : fmt(position),
        () =>
          this.copy(
            position === null
              ? this.positionText(column, column)
              : String(position),
            position === null ? "the position" : fmt(position),
          ),
      );
      const around = this.consensusAround(column);
      add(
        "Copy consensus around here",
        around.span,
        () => this.copy(around.bases, `${around.bases.length} bp`),
        { disabled: !around.bases },
      );
    }

    this.menu.replaceChildren(...items);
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
    const focusTarget =
      (options.refocus &&
        this.menu.querySelector(`[data-role="${options.refocus}"]`)) ||
      this.menu.querySelector("button:not(:disabled)");
    focusTarget?.focus({ preventScroll: true });
  }

  // A read's own menu (its name), or a sample's (Alleles by sample).
  fillRowMenu(target, { title, sub, add, rule }) {
    const filtered = Boolean(this.rowFilter);
    const showAll = () => {
      if (!filtered) return;
      rule();
      add("Show all reads", "", () => this.setRowFilter(null));
    };
    if (target.kind === "sample") {
      const sample = this.samples[target.sample];
      const rows = sample.rows;
      title.append(el("span", "", sample.name));
      sub.textContent = `${rows.length} read${rows.length === 1 ? "" : "s"}: ${rows.map((index) => this.rows[index].label).join(", ")}`;
      add(`Show only ${sample.name}`, "view only", () =>
        this.setRowFilter({ mode: "sample", sample: sample.name }),
      );
      add(
        `Hide ${sample.name}`,
        "view only",
        () =>
          this.setRowFilter({
            mode: "hide",
            sources: rows.map((index) => this.rows[index].source),
          }),
        { disabled: rows.length >= this.shownCount() },
      );
      showAll();
      return;
    }
    const index = target.row;
    const row = this.rows[index];
    const sampleIndex = this.sampleOfRow[index];
    const sample = this.samples[sampleIndex];
    const qualities = [];
    for (const quality of row.qual)
      if (quality !== 255) qualities.push(quality);
    const meanQ = qualities.length
      ? Math.round(qualities.reduce((a, b) => a + b, 0) / qualities.length)
      : null;
    const kept = row.read ? row.read.kept[1] - row.read.kept[0] : null;
    title.append(
      el("span", "", `${row.strand === "forward" ? "→" : "←"} ${row.label}`),
    );
    sub.textContent = [
      this.samples.length > 1 && sample ? sample.name : null,
      row.strand === "forward" ? "forward" : "reverse",
      kept === null ? null : `${fmt(kept)} bp kept`,
      meanQ === null ? null : `mean Q${meanQ}`,
    ]
      .filter(Boolean)
      .join(" · ");
    const alone = this.shownCount() <= 1;
    // A sample of more reads than this one: show them all.
    if (this.samples.length > 1 && sample && sample.rows.length > 1)
      add(
        `Show only ${sample.name}`,
        `its ${sample.rows.length} read${sample.rows.length === 1 ? "" : "s"}`,
        () => this.setRowFilter({ mode: "sample", sample: sample.name }),
      );
    add(
      "Show only this read",
      "view only",
      () => this.setRowFilter({ mode: "read", sources: [row.source] }),
      { disabled: alone },
    );
    add(
      "Hide this read",
      "view only",
      () => this.setRowFilter({ mode: "hide", sources: [row.source] }),
      { disabled: alone },
    );
    if (this.removeInfo) {
      rule();
      const min = this.removeInfo.min_reads ?? 1;
      const allowed = this.rows.length > min;
      add(
        this.removeInfo.label || "Remove",
        allowed
          ? this.removeInfo.note || "recomputes the calls"
          : `needs ${min} read${min === 1 ? "" : "s"}`,
        () => this.requestRemove(index),
        { disabled: !allowed },
      ).classList.add("abi-av-danger");
    }
    rule();
    const first = row.span ? row.span[0] : 0;
    add(
      this.openLabel(index) || "Open in Sequence Viewer",
      kept === null ? "O" : `${fmt(kept)} bp`,
      () => this.requestOpen(index, first),
      { strong: true },
    );
    showAll();
  }

  closeMenu() {
    if (!this.menu || this.menu.hidden) return;
    this.menu.hidden = true;
    this.menu.replaceChildren();
    this.menuOpen = false;
  }

  // The target a click at (clientX, clientY) on the canvas points at.
  targetAt(clientX, clientY) {
    const box = this.canvas.getBoundingClientRect();
    const x = clientX - box.left;
    const y = clientY - box.top;
    if (x < GUTTER) {
      // A read's name: its own menu.
      const whole = prefs.zoom === "whole";
      const tops = whole ? this.wholeLayout() : this.layout();
      if (y < tops.rowsTop) return null;
      const index = tops.rows.findIndex(
        (top, i) =>
          this.isShown(i) &&
          y >= top &&
          y <
            (whole
              ? top + WHOLE.read
              : (this.nextTop(tops, i) ?? tops.end + ROW.pad)),
      );
      return index >= 0 ? { kind: "name", row: index } : null;
    }
    if (prefs.zoom === "whole") {
      if (!this.wholeScale) return null;
      const column = clamp(
        Math.floor((x - GUTTER) / this.wholeScale),
        0,
        this.data.length - 1,
      );
      const tops = this.wholeLayout();
      const index =
        y < tops.rowsTop
          ? -1
          : tops.rows.findIndex(
              (top, i) => this.isShown(i) && y >= top && y < top + WHOLE.read,
            );
      if (index < 0) return { kind: "column", column, whole: true };
      // A mark within a few pixels wins: marks are hard to hit at this zoom.
      const slack = 5 / this.wholeScale;
      const mark = this.disagreements.findIndex(
        (item) =>
          item.rows.includes(index) &&
          column >= item.start - slack &&
          column <= item.end + slack,
      );
      if (mark >= 0)
        return { kind: "item", item: this.disagreements[mark], index: mark };
      return this.rows[index].bases[column] === " "
        ? { kind: "column", column, whole: true }
        : { kind: "read", row: index, column, whole: true };
    }
    const column = this.columnAt(clientX);
    if (column === null || column < 0 || column >= this.data.length)
      return null;
    const tops = this.layout();
    const index =
      y < tops.rowsTop
        ? -1
        : tops.rows.findIndex(
            (top, i) =>
              this.isShown(i) &&
              y >= top &&
              y < (this.nextTop(tops, i) ?? tops.end + ROW.pad),
          );
    if (index >= 0 && this.rows[index].bases[column] !== " ")
      return { kind: "read", row: index, column };
    return { kind: "column", column };
  }

  // Where row i ends, when another shown row is drawn under it.
  nextTop(tops, i) {
    return i === tops.last ? null : tops.ends[i];
  }

  // Shift+F10, the menu key or the ⋯ button: the menu for the selected column
  // (or the current disagreement), on the read that disagrees there.
  openMenuHere(anchor) {
    if (!this.data) return;
    const item = this.activeItem();
    const column = this.selected ?? item?.start ?? null;
    if (column === null) return;
    const covering = this.rows
      .map((_row, index) => index)
      .filter(
        (index) =>
          this.isShown(index) && this.rows[index].bases[column] !== " ",
      );
    const rowIndex =
      this.pickedCovering(column) ??
      item?.rows?.find((index) => covering.includes(index)) ??
      covering[0];
    if (prefs.zoom === "whole") {
      prefs.zoom = "bases";
      savePrefs();
      this.applyZoom();
    }
    const visible = this.visibleColumns();
    if (column < this.offset || column > this.offset + visible - 1)
      this.centreOn(column);
    let clientX;
    let clientY;
    if (anchor) {
      const box = anchor.getBoundingClientRect();
      clientX = box.left;
      clientY = box.bottom;
    } else {
      if (rowIndex !== undefined) this.revealRow(rowIndex);
      const box = this.canvas.getBoundingClientRect();
      const tops = this.layout();
      clientX = box.left + this.x(column) + this.colWidth();
      clientY =
        box.top +
        (rowIndex === undefined
          ? (tops.reference ?? tops.consensus) + ROW.reference
          : (this.nextTop(tops, rowIndex) ?? tops.end + ROW.pad));
    }
    this.openMenu(
      rowIndex === undefined
        ? { kind: "column", column }
        : { kind: "read", row: rowIndex, column },
      clientX,
      clientY,
    );
  }

  // O: open the read that disagrees (or the first that covers) at the
  // selected column.
  openHere() {
    const item = this.activeItem();
    const column = this.selected ?? item?.start ?? null;
    if (column === null) return;
    const covering = this.rows
      .map((_row, index) => index)
      .filter(
        (index) =>
          this.isShown(index) && this.rows[index].bases[column] !== " ",
      );
    const rowIndex =
      this.pickedCovering(column) ??
      item?.rows?.find((index) => covering.includes(index)) ??
      covering[0];
    if (rowIndex !== undefined) this.requestOpen(rowIndex, column);
  }

  // ---- navigation -----------------------------------------------------------

  goTo(index) {
    const count = this.disagreements.length;
    if (!count) return;
    this.current = ((index % count) + count) % count;
    this.selected = null;
    const item = this.disagreements[this.current];
    this.orderFor(item);
    if (prefs.zoom === "whole") {
      prefs.zoom = "bases";
      savePrefs();
      this.applyZoom();
    }
    this.centreOn((item.start + item.end) / 2);
    this.markTable();
    const row = this.tableBody.querySelector(".abi-av-current");
    row?.scrollIntoView({ block: "nearest" });
    this.updateStatus();
    this.requestDraw();
  }

  step(direction) {
    if (!this.disagreements.length) return;
    if (this.current < 0) {
      const centre = this.offset + this.visibleColumns() / 2;
      const next = this.disagreements.findIndex((item) => item.start >= centre);
      this.goTo(direction > 0 ? Math.max(next, 0) : next > 0 ? next - 1 : -1);
      return;
    }
    this.goTo(this.current + direction);
  }

  selectColumn(column) {
    this.selected = clamp(column, 0, this.data.length - 1);
    const index = this.disagreements.findIndex(
      (item) => item.start <= this.selected && item.end >= this.selected,
    );
    if (index >= 0) this.current = index;
    this.markTable();
    this.updateStatus();
    this.requestDraw();
  }

  columnAt(clientX) {
    const box = this.canvas.getBoundingClientRect();
    const x = clientX - box.left;
    if (x < GUTTER) return null;
    return Math.floor(this.offset + (x - GUTTER) / this.colWidth());
  }

  setColumnWidth(width) {
    const centre = this.offset + this.visibleColumns() / 2;
    prefs.col = clamp(width, MIN_COL, MAX_COL);
    savePrefs();
    this.offset = centre - this.visibleColumns() / 2;
    this.applyZoom();
    this.requestDraw();
  }

  // ---- events ---------------------------------------------------------------

  bindEvents() {
    for (const button of this.zoomBtns)
      this.listen(button, "click", () => {
        prefs.zoom = button.dataset.zoom === "whole" ? "whole" : "bases";
        savePrefs();
        this.applyZoom();
        this.requestDraw();
      });
    this.listen(this.narrowerBtn, "click", () =>
      this.setColumnWidth(prefs.col - 2),
    );
    this.listen(this.widerBtn, "click", () =>
      this.setColumnWidth(prefs.col + 2),
    );
    this.listen(this.exportBtn, "click", () => this.openExport());
    const toggles = [
      [this.showTraces, "traces"],
      [this.showTranslation, "translation"],
      [this.showDots, "dots"],
      [this.showSampleProtein, "sampleProtein"],
    ];
    for (const [input, name] of toggles)
      this.listen(input, "change", () => {
        prefs[name] = input.checked;
        savePrefs();
        this.applyZoom();
        this.requestDraw();
      });
    this.listen(this.onlyVarying, "change", () => {
      prefs.varying = this.onlyVarying.checked;
      savePrefs();
      this.renderMatrix();
    });
    for (const button of this.stepBtns)
      this.listen(button, "click", () =>
        this.setStepAll(button.dataset.step === "all"),
      );
    this.listen(this.prevBtn, "click", () => this.step(-1));
    this.listen(this.nextBtn, "click", () => this.step(1));
    this.listen(this.openBtn, "click", () => {
      if (this.openTarget)
        this.requestOpen(this.openTarget.row, this.openTarget.column);
    });
    this.listen(this.moreBtn, "click", () => {
      if (this.menuOpen) this.closeMenu();
      else this.openMenuHere(this.moreBtn);
    });

    // Base menu: right-click a base, a column, a whole-view mark or a table row.
    this.listen(this.canvas, "contextmenu", (event) => {
      if (!this.data || !this.setTrigger) return;
      const target = this.targetAt(event.clientX, event.clientY);
      if (!target) return;
      event.preventDefault();
      // Right-clicking a read's base or name picks that read too.
      if (target.kind === "read" || target.kind === "name")
        this.selectedRow = target.row;
      if (
        target.kind !== "item" &&
        target.kind !== "name" &&
        prefs.zoom !== "whole"
      )
        this.selectColumn(target.column);
      else if (target.kind === "name") {
        this.updateStatus();
        this.requestDraw();
      }
      this.openMenu(target, event.clientX, event.clientY, {
        showBases: Boolean(target.whole),
      });
    });
    this.listen(this.matrixBody, "contextmenu", (event) => {
      const tr = event.target.closest?.("tr[data-sample]");
      if (!tr || !this.setTrigger) return;
      event.preventDefault();
      this.openMenu(
        { kind: "sample", sample: Number(tr.dataset.sample) },
        event.clientX,
        event.clientY,
      );
    });
    this.listen(this.showAllBtn, "click", () => this.setRowFilter(null));
    this.listen(this.tableBody, "contextmenu", (event) => {
      const tr = event.target.closest?.("tr[data-index]");
      if (!tr || !this.setTrigger) return;
      event.preventDefault();
      const index = Number(tr.dataset.index);
      this.openMenu(
        { kind: "item", item: this.disagreements[index], index },
        event.clientX,
        event.clientY,
      );
    });
    this.listen(this.menu, "keydown", (event) => {
      const buttons = [...this.menu.querySelectorAll("button:not(:disabled)")];
      const at = buttons.indexOf(document.activeElement);
      if (event.key === "ArrowDown" || event.key === "ArrowUp") {
        event.preventDefault();
        const step = event.key === "ArrowDown" ? 1 : -1;
        buttons[(at + step + buttons.length) % buttons.length]?.focus();
      } else if (event.key === "Home" || event.key === "End") {
        event.preventDefault();
        buttons[event.key === "Home" ? 0 : buttons.length - 1]?.focus();
      } else if (event.key === "Escape" || event.key === "Tab") {
        event.preventDefault();
        this.closeMenu();
        this.canvas.focus({ preventScroll: true });
      }
    });
    this.listen(document, "pointerdown", (event) => {
      if (
        this.menuOpen &&
        !this.menu.contains(event.target) &&
        event.target !== this.moreBtn
      )
        this.closeMenu();
    });

    this.listen(this.tableBody, "click", (event) => {
      const tr = event.target.closest?.("tr[data-index]");
      if (tr) this.goTo(Number(tr.dataset.index));
    });
    this.listen(this.samplesEl, "click", (event) => {
      const cell = event.target.closest?.("[data-site]");
      if (cell) {
        this.goToSite(Number(cell.dataset.site));
        return;
      }
      // A sample's name picks its first shown read.
      const name = event.target.closest?.("tbody th.abi-av-matrix-name");
      if (!name) return;
      const sample = this.samples[Number(name.parentElement.dataset.sample)];
      const first = sample?.rows.find((index) => this.isShown(index));
      if (first !== undefined) this.selectRow(first, true);
    });
    this.listen(this.matrixBody, "pointerover", (event) => {
      const tr = event.target.closest?.("tr[data-sample]");
      const sample = tr ? Number(tr.dataset.sample) : null;
      if (sample === this.hoverSample) return;
      this.hoverSample = sample;
      this.requestDraw();
    });
    this.listen(this.matrixBody, "pointerleave", () => {
      if (this.hoverSample === null) return;
      this.hoverSample = null;
      this.requestDraw();
    });

    // The Samples tab: its switches, root, downloads, and its rows and cells.
    this.listen(this.treeEl, "click", (event) => {
      const target = event.target;
      if (target.closest?.(".abi-av-tree-expand")) {
        this.openTreeModal();
        return;
      }
      const setting = target.closest?.(
        "[data-tree-beside], [data-tree-values], [data-tree-merge]",
      );
      if (setting) {
        if (setting.dataset.treeBeside)
          prefs.treeBeside = setting.dataset.treeBeside;
        if (setting.dataset.treeValues)
          prefs.treeValues = setting.dataset.treeValues;
        if (setting.dataset.treeMerge)
          prefs.treeMerge = setting.dataset.treeMerge === "one";
        savePrefs();
        this.renderTree();
        return;
      }
      const download = target.closest?.("[data-tree-download]");
      if (download) {
        this.downloadTree(download.dataset.treeDownload);
        return;
      }
      const go = target.closest?.(".abi-av-tree-go");
      if (go) {
        const column = Number(go.dataset.column);
        // It is shown in the alignment, which the expanded view covers.
        if (this.treeModalOpen) this.closeTreeModal();
        if (prefs.zoom === "whole") {
          prefs.zoom = "bases";
          savePrefs();
          this.applyZoom();
        }
        this.selectColumn(column);
        this.centreOn(column);
        return;
      }
      const cell = target.closest?.("td[data-pair]");
      if (cell) {
        const [a, b] = cell.dataset.pair.split(",").map(Number);
        this.treePick = { pair: [a, b] };
        this.renderTreeDetail();
        this.markTreeRows();
        return;
      }
      const row = target.closest?.(".abi-av-tree-table tbody tr[data-tip]");
      if (row) this.pickTreeTip(Number(row.dataset.tip));
    });
    for (const group of this.groupingSwitches)
      this.listen(group, "click", (event) => {
        const button = event.target.closest?.("[data-grouping]");
        if (button) this.requestGrouping(button.dataset.grouping);
      });
    this.listen(this.treeModalClose, "click", () => this.closeTreeModal());
    this.listen(this.treeModal, "click", (event) => {
      if (event.target === this.treeModal) this.closeTreeModal();
    });
    this.listen(document, "keydown", (event) => {
      if (this.treeModalOpen && event.key === "Escape") {
        event.preventDefault();
        event.stopPropagation();
        this.closeTreeModal();
      }
    });
    this.listen(this.treeFind, "input", () => this.findInTree(0));
    this.listen(this.treeFind, "keydown", (event) => {
      if (event.key === "Enter") {
        event.preventDefault();
        this.findInTree(event.shiftKey ? -1 : 1);
      } else if (event.key === "Escape" && this.treeFind.value) {
        // Clears the box first; a second Esc closes the expanded view.
        event.preventDefault();
        event.stopPropagation();
        this.treeFind.value = "";
        this.findInTree(0);
      }
    });
    this.listen(this.treeRootSelect, "change", () => {
      const value = this.treeRootSelect.value;
      treeRoots.set(
        this.data.id,
        value === "mid" ? "mid" : this.tree.tips[Number(value)].name,
      );
      this.renderTree();
    });
    this.listen(this.treeTable, "pointerover", (event) => {
      const row = event.target.closest?.("tbody tr[data-tip]");
      this.pointTreeTip(row ? Number(row.dataset.tip) : null);
    });
    this.listen(this.treeTable, "pointerleave", () => this.pointTreeTip(null));
    // Rows can change height (a window resize wraps the groups' text).
    if (typeof ResizeObserver !== "undefined") {
      this.treeResize = new ResizeObserver(() => this.drawTreeFigure());
      this.treeResize.observe(this.treeTable);
      this.treeResize.observe(this.treeBody);
    }
    this.listen(this.samplesEl, "keydown", (event) => {
      const cell = event.target.closest?.("th[data-site]");
      if (cell && (event.key === "Enter" || event.key === " ")) {
        event.preventDefault();
        this.goToSite(Number(cell.dataset.site));
      }
    });
    this.listen(this.tableBody, "keydown", (event) => {
      const tr = event.target.closest?.("tr[data-index]");
      if (tr && (event.key === "Enter" || event.key === " ")) {
        event.preventDefault();
        this.goTo(Number(tr.dataset.index));
      }
    });

    // Main canvas: drag to move, click to pick a column (bases), click to jump (whole).
    this.listen(this.canvas, "pointerdown", (event) => {
      if (!this.data || event.button !== 0) return;
      this.closeMenu();
      this.drag = { x: event.clientX, offset: this.offset, moved: false };
      this.canvas.setPointerCapture(event.pointerId);
    });
    this.listen(this.canvas, "pointermove", (event) => {
      this.lastPointer = { clientX: event.clientX, clientY: event.clientY };
      if (!this.drag) {
        if (this.data) this.hoverAt(event.clientX, event.clientY);
        return;
      }
      if (prefs.zoom === "whole") return;
      const dx = event.clientX - this.drag.x;
      if (Math.abs(dx) > 3) this.drag.moved = true;
      if (!this.drag.moved) return;
      this.offset = this.drag.offset - dx / this.colWidth();
      this.clampOffset();
      this.requestDraw();
    });
    this.listen(this.canvas, "pointerup", (event) => {
      const drag = this.drag;
      this.drag = null;
      if (!drag || drag.moved || !this.data) return;
      const box = this.canvas.getBoundingClientRect();
      if (event.clientX - box.left < GUTTER) {
        // A read's name picks it; the ⋯ at its end opens its menu.
        const target = this.targetAt(event.clientX, event.clientY);
        if (target?.kind !== "name") return;
        if (this.setTrigger && event.clientX - box.left >= GUTTER - MENU_DOTS)
          this.openMenu(target, event.clientX, event.clientY);
        else this.selectRow(target.row);
        return;
      }
      if (prefs.zoom === "whole") {
        const x = event.clientX - box.left;
        if (x < GUTTER || !this.wholeScale) return;
        const column = Math.floor((x - GUTTER) / this.wholeScale);
        const row = this.rowAtY(event.clientY);
        prefs.zoom = "bases";
        savePrefs();
        this.applyZoom();
        if (row !== null) this.selectedRow = row;
        this.selectColumn(column);
        this.centreOn(column);
        return;
      }
      // A base picks its column and its read; the reference or the consensus
      // picks the column and keeps the read.
      const column = this.columnAt(event.clientX);
      if (column === null) return;
      const row = this.rowAtY(event.clientY);
      if (row !== null) this.selectedRow = row;
      this.selectColumn(column);
    });
    this.listen(this.canvas, "pointerleave", () => {
      this.lastPointer = null;
      this.canvas.style.cursor = "";
      if (this.hoverRow === null) return;
      this.hoverRow = null;
      this.requestDraw();
    });
    this.listen(
      this.canvas,
      "wheel",
      (event) => {
        if (!this.data || prefs.zoom === "whole") return;
        const dx =
          Math.abs(event.deltaX) > Math.abs(event.deltaY)
            ? event.deltaX
            : event.shiftKey
              ? event.deltaY
              : 0;
        if (!dx) return;
        event.preventDefault();
        this.closeMenu();
        this.offset += dx / this.colWidth();
        this.clampOffset();
        this.requestDraw();
      },
      { passive: false },
    );
    this.listen(this.canvas, "keydown", (event) => {
      if (!this.data) return;
      if (
        event.key === "ContextMenu" ||
        (event.key === "F10" && event.shiftKey)
      ) {
        event.preventDefault();
        this.openMenuHere(null);
        return;
      }
      if (event.key === "Escape" && this.menuOpen) {
        event.preventDefault();
        this.closeMenu();
        return;
      }
      if ((event.key === "o" || event.key === "O") && this.setTrigger) {
        event.preventDefault();
        this.openHere();
        return;
      }
      const keys = {
        ArrowLeft: () =>
          this.selectColumn((this.selected ?? Math.round(this.offset)) - 1),
        ArrowRight: () =>
          this.selectColumn((this.selected ?? Math.round(this.offset)) + 1),
        ArrowUp: () => this.stepRow(-1),
        ArrowDown: () => this.stepRow(1),
        // The read first, then the column.
        Escape: () => {
          if (this.selectedRow !== null) this.selectRow(null);
          else if (this.selected !== null) {
            this.selected = null;
            this.markTable();
            this.markMatrix();
            this.updateStatus();
            this.requestDraw();
          }
        },
        n: () => this.step(1),
        p: () => this.step(-1),
        "+": () => this.setColumnWidth(prefs.col + 2),
        "=": () => this.setColumnWidth(prefs.col + 2),
        "-": () => this.setColumnWidth(prefs.col - 2),
        Home: () => {
          this.offset = this.data.covered ? this.data.covered[0] : 0;
          this.requestDraw();
        },
        End: () => {
          this.offset =
            (this.data.covered ? this.data.covered[1] : this.data.length) -
            this.visibleColumns() +
            2;
          this.clampOffset();
          this.requestDraw();
        },
      };
      const action = keys[event.key];
      if (!action) return;
      event.preventDefault();
      action();
      if (
        (event.key === "ArrowLeft" || event.key === "ArrowRight") &&
        this.selected !== null
      ) {
        const visible = this.visibleColumns();
        if (
          this.selected < this.offset + 2 ||
          this.selected > this.offset + visible - 3
        )
          this.centreOn(this.selected);
      }
    });

    // Overview: click or drag to move the shown part.
    const moveTo = (event) => {
      if (!this.data || !this.overviewScale) return;
      const box = this.overview.getBoundingClientRect();
      const column = (event.clientX - box.left - 4) / this.overviewScale;
      this.offset = column - this.visibleColumns() / 2;
      this.clampOffset();
      this.requestDraw();
    };
    this.listen(this.overview, "pointerdown", (event) => {
      this.overviewDrag = true;
      this.overview.setPointerCapture(event.pointerId);
      moveTo(event);
    });
    this.listen(this.overview, "pointermove", (event) => {
      if (this.overviewDrag) moveTo(event);
    });
    this.listen(this.overview, "pointerup", () => {
      this.overviewDrag = false;
    });

    // Panes: the reads scroll in the main pane; tabs, hide or show, and the
    // divider above the bottom pane.
    this.listen(this.mainEl, "scroll", () => this.onScroll(), {
      passive: true,
    });
    // Tabs are delegated: the page's own tables add theirs on each load.
    this.listen(this.tabStrip, "click", (event) => {
      const button = event.target.closest?.(".abi-tv-tab");
      if (button) this.showTab(button.dataset.tab);
    });
    this.listen(this.collapseBtn, "click", () => this.toggleBottom());
    // A page table's row: pointing at it bands its read, clicking picks it.
    const pageRow = (event) =>
      event.target.closest?.(".abi-av-page-table tr[data-row]") || null;
    this.listen(this.bottomEl, "click", (event) => {
      const tr = pageRow(event);
      if (tr) this.selectRow(Number(tr.dataset.row), true);
    });
    this.listen(this.bottomEl, "keydown", (event) => {
      const tr = pageRow(event);
      if (tr && (event.key === "Enter" || event.key === " ")) {
        event.preventDefault();
        this.selectRow(Number(tr.dataset.row), true);
      }
    });
    this.listen(this.bottomEl, "pointerover", (event) => {
      if (!event.target.closest?.(".abi-av-page-table")) return;
      const tr = pageRow(event);
      const row = tr ? Number(tr.dataset.row) : null;
      if (row === this.hoverRow) return;
      this.hoverRow = row;
      this.requestDraw();
    });
    this.listen(this.bottomEl, "pointerout", (event) => {
      if (
        !event.target.closest?.(".abi-av-page-table") ||
        event.relatedTarget?.closest?.(".abi-av-page-table")
      )
        return;
      if (this.hoverRow === null) return;
      this.hoverRow = null;
      this.requestDraw();
    });
    this.listen(this.dividerEl, "mousedown", (event) => event.preventDefault());
    this.listen(this.dividerEl, "pointerdown", (event) => {
      if (!this.bottomIsOpen()) return;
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
      this.layoutPanes();
      prefs.bottom = this.bottomWanted;
      this.requestDraw();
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
      this.setBottomOpen(true);
      const step = event.key === "ArrowUp" ? 24 : -24;
      prefs.bottom = this.bottomEl.offsetHeight + step;
      this.layoutPanes();
      prefs.bottom = this.bottomWanted;
      savePrefs();
      this.requestDraw();
    });
    this.listen(window, "resize", () => {
      if (!this.panes) return;
      this.fitToWindow();
      this.requestDraw();
    });

    this.resizeObserver = new ResizeObserver(() => {
      if (!this.data) return;
      if (this.panes) this.fitToWindow();
      else this.applyZoom();
      this.requestDraw();
    });
    this.resizeObserver.observe(this.root);
    // Panes: the toolbar or status bar wrapping changes the main pane.
    this.resizeObserver.observe(this.mainEl);
    this.resizeObserver.observe(this.statusEl);
    this.resizeObserver.observe(this.toolbarEl);
  }
}

export default function (component) {
  const { data, parentElement, setTriggerValue } = component;
  let viewer = viewers.get(parentElement);
  if (!viewer) {
    viewer = new AlignmentViewer(parentElement);
    viewers.set(parentElement, viewer);
  }
  viewer.update(data, setTriggerValue);
  return () => {
    viewer.destroy();
    viewers.delete(parentElement);
  };
}
