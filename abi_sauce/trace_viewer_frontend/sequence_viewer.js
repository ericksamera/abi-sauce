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
const LINEAR = Object.freeze({ width: 1344, margin: 28, top: 44, lane: 22 });
const MAX_LABEL_ROWS = 4;
// Features under a selection listed one by one in its menu.
const MENU_FEATURES = 5;
// At most this many matches become features in one go.
const MAX_MATCH_FEATURES = 200;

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
const fmt = (number) => number.toLocaleString("en-US");
const complement = (text) =>
  [...text].map((letter) => COMPLEMENT[letter] || "N").join("");
const reverseComplement = (text) => [...complement(text)].reverse().join("");

const prefs = loadPrefs();
const viewers = new WeakMap();

function loadPrefs() {
  const defaults = { features: true, translation: true, bothStrands: false };
  try {
    const stored = JSON.parse(window.localStorage.getItem(PREFS_KEY) || "{}");
    return {
      features: stored.features !== false,
      translation: stored.translation !== false,
      bothStrands: stored.bothStrands === true,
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
      <div class="abi-tv-toolbar">
        <span class="abi-tv-seqtitle">Sequence</span>
        <label class="abi-tv-ctl abi-sv-if-features"><input type="checkbox" class="abi-sv-show-features">Features</label>
        <label class="abi-tv-ctl abi-sv-if-features"><input type="checkbox" class="abi-sv-show-translation">Translation</label>
        <label class="abi-tv-ctl"><input type="checkbox" class="abi-sv-show-both">Both strands</label>
        <input type="search" class="abi-tv-find abi-sv-find" placeholder="Find bases or a feature" aria-label="Find bases or a feature" spellcheck="false" autocomplete="off">
        <span class="abi-tv-find-count" role="status"></span>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-sv-copy">Copy sequence</button>
        <button type="button" class="abi-tv-btn abi-sv-copy-fasta">Copy FASTA</button>
      </div>
      <div class="abi-sv-seq" tabindex="0" aria-label="Sequence with features"></div>
      <div class="abi-tv-status abi-sv-status">
        <span class="abi-sv-detail"></span>
        <span class="abi-sv-note"></span>
        <span class="abi-tv-sel"></span>
        <span class="abi-tv-spacer"></span>
        <button type="button" class="abi-tv-btn abi-sv-add" hidden>Add feature</button>
        <button type="button" class="abi-tv-btn abi-sv-copy-dna" hidden>Copy DNA</button>
        <button type="button" class="abi-tv-btn abi-sv-copy-protein" hidden>Copy protein</button>
        <button type="button" class="abi-tv-btn abi-sv-edit" hidden>Edit</button>
        <button type="button" class="abi-tv-btn abi-sv-delete" hidden>Delete</button>
      </div>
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
    this.copyFastaBtn = $(".abi-sv-copy-fasta");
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

    this.data = null;
    this.signature = null;
    this.mode = "viewer";
    this.editable = false;
    this.menuOpen = false;
    this.setTrigger = null;
    this.selectNonce = null;
    this.selected = null;
    this.hits = [];
    this.hitIndex = -1;
    this.featureHits = [];
    this.selRange = null;
    this.perLine = 0;
    this.lineTops = [];
    this.viewMarker = null;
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
    this.resizeObserver?.disconnect();
    for (const remove of this.listeners) remove();
    this.listeners = [];
    this.root.remove();
  }

  // ---- data -------------------------------------------------------------

  update(data, setTriggerValue) {
    if (!data || !data.sequence) return;
    this.setTrigger = setTriggerValue || null;
    const mode = data.mode === "features" ? "features" : "viewer";
    const editable = mode === "viewer" && Boolean(data.editable);
    const signature = `${mode}\u0000${data.record}\u0000${data.orientation}\u0000${data.length}\u0000${data.features.length}\u0000${data.features_key ?? ""}\u0000${data.sequence.slice(0, 64)}`;
    if (signature !== this.signature) {
      this.signature = signature;
      this.mode = mode;
      this.editable = editable;
      this.closeMenu();
      this.load(data);
    } else if (editable !== this.editable) {
      this.editable = editable;
      this.updateStatus();
    }
    this.applySelection(data);
  }

  load(data) {
    this.data = data;
    this.root.classList.toggle("abi-sv-mode-viewer", this.mode === "viewer");
    this.root.classList.toggle(
      "abi-sv-mode-features",
      this.mode === "features",
    );
    this.shownLength = Math.min(data.length, MAX_BASES);
    this.features = data.features.map((feature) => ({
      ...feature,
      textColour: this.readableOn(feature.colour),
    }));
    this.assignLanes();
    this.selected = null;
    this.selRange = null;
    this.perLine = 0;
    this.layout.classList.toggle(
      "abi-sv-circular",
      data.topology === "circular",
    );
    this.layout.classList.toggle("abi-sv-linear", data.topology !== "circular");
    this.layout.classList.toggle("abi-sv-plain", this.features.length === 0);
    this.renderTable();
    this.renderSequence(true);
    this.renderMap();
    this.runFind();
    this.updateStatus();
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
    this.selectFeature(request.id, true, true);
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
    this.probe.textContent = "ACGTACGTAC";
    const width = this.probe.getBoundingClientRect().width / 10;
    this.probe.textContent = "";
    return width || 8;
  }

  renderSequence(force) {
    const data = this.data;
    if (!data || this.mode !== "viewer") return;
    const charW = this.charWidth();
    this.seqEl.style.setProperty("--abi-sv-ch", `${charW}px`);
    const digits = fmt(this.shownLength).length;
    const available = (this.seqEl.clientWidth || 800) - 28;
    const perLine = clamp(
      Math.floor((available / charW - digits - 5) / 10) * 10,
      10,
      200,
    );
    if (!force && perLine === this.perLine) return;
    this.perLine = perLine;
    const anchor = this.viewRange?.[0];

    const selected = this.selected;
    const coding =
      selected && selected.translation && prefs.translation
        ? this.codonsByLine(selected)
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

    const fragment = document.createDocumentFragment();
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
    }
    this.seqEl.replaceChildren(fragment);
    this.lineTops = [...this.seqEl.querySelectorAll(".abi-sv-line")].map(
      (node) => node.offsetTop,
    );
    if (anchor) this.scrollToPosition(anchor, false);
    this.updateViewRange();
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

    for (let tick = Math.ceil(start / 10) * 10; tick <= end; tick += 10) {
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
    const bases = el(
      "div",
      "abi-sv-bases",
      data.sequence.slice(start - 1, end),
    );
    bases.dataset.start = String(start);
    bases.style.top = `${y}px`;
    body.appendChild(bases);
    y += ROW.bases;

    if (prefs.bothStrands) {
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
      const fits = length >= feature.name.length + 3;
      if (index === 0 && fits) {
        bar.textContent = feature.name;
      } else if (
        index === visible.length - 1 &&
        !visible.some(([x, z]) => z - x + 1 >= feature.name.length + 3)
      ) {
        const outside = el("span", "abi-sv-feat-label", feature.name);
        outside.dataset.feature = String(feature.id);
        outside.style.cssText = `top:${top}px;left:${ch(b + 1)}`;
        body.appendChild(outside);
      }
      body.appendChild(bar);
    });
  }

  scrollToPosition(position, smooth = true) {
    if (!this.lineTops.length) return;
    const line = clamp(
      Math.floor((position - 1) / this.perLine),
      0,
      this.lineTops.length - 1,
    );
    this.seqEl.scrollTo({
      top: Math.max(0, this.lineTops[line] - 8),
      behavior: smooth ? "smooth" : "auto",
    });
  }

  updateViewRange() {
    if (!this.lineTops.length) return;
    const top = this.seqEl.scrollTop;
    const bottom = top + this.seqEl.clientHeight;
    let first = 0;
    while (
      first + 1 < this.lineTops.length &&
      this.lineTops[first + 1] <= top + 4
    )
      first += 1;
    let last = first;
    while (last + 1 < this.lineTops.length && this.lineTops[last + 1] < bottom)
      last += 1;
    this.viewRange = [
      first * this.perLine + 1,
      Math.min(this.shownLength, (last + 1) * this.perLine),
    ];
    this.drawViewMarker();
  }

  // ---- map ----------------------------------------------------------------

  // The viewer always gets the linear overview (for a circular record too);
  // the dialog gets the circular map, and no map for a linear record.
  renderMap() {
    const data = this.data;
    this.viewMarker = null;
    let map = null;
    if (this.mode === "viewer") map = this.linearMap();
    else if (data.topology === "circular") map = this.circularMap();
    if (map) this.mapEl.replaceChildren(map);
    else this.mapEl.replaceChildren();
    this.drawViewMarker();
    this.markSelection();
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

  circularMap() {
    const data = this.data;
    const root = svg("svg", {
      viewBox: `0 0 ${CIRCLE.width} ${CIRCLE.height}`,
      role: "img",
      "aria-label": `Circular map of ${data.name}`,
    });
    this.viewMarker = svg("path", { class: "abi-sv-view" });
    root.appendChild(this.viewMarker);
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
          feature.length / data.length >= 0.012 ||
          ["CDS", "gene"].includes(feature.type),
      )
      .slice(0, 16)
      .map((feature) => ({
        feature,
        angle: (this.angle(feature.start) + this.angle(feature.end + 1)) / 2,
      }))
      .sort((a, b) => a.angle - b.angle);
    let previous = -Infinity;
    for (const label of labelled) {
      label.angle = Math.max(label.angle, previous + 0.2);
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
        label.feature.name.length > 24
          ? `${label.feature.name.slice(0, 23)}…`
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
    this.viewMarker = svg("rect", {
      class: "abi-sv-view",
      y: 2,
      height: height - 4,
      rx: 4,
    });
    root.appendChild(this.viewMarker);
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
    const marker = this.viewMarker;
    if (!marker || !this.viewRange || !this.data) return;
    const [from, to] = this.viewRange;
    if (this.showsCircularMap()) {
      const a = this.angle(from);
      const b = this.angle(to + 1);
      if (b - a >= 2 * Math.PI - 0.01) {
        marker.setAttribute("d", "");
        return;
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
    } else {
      const x0 = this.linearX(from) - 3;
      const x1 = this.linearX(to) + 3;
      marker.setAttribute("x", x0.toFixed(1));
      marker.setAttribute("width", Math.max(6, x1 - x0).toFixed(1));
    }
  }

  // ---- selection and status -------------------------------------------------

  // Clicking the selected feature again clears the selection, unless force.
  selectFeature(id, scroll = true, force = false) {
    const feature = this.features.find((item) => item.id === id) || null;
    const previous = this.selected;
    this.selected =
      !force && previous && feature && previous.id === feature.id
        ? null
        : feature;
    this.renderSequence(true);
    this.markSelection();
    this.updateStatus();
    if (this.selected && scroll) this.scrollToPosition(this.selected.start);
  }

  markSelection() {
    const id = this.selected ? String(this.selected.id) : null;
    for (const node of this.root.querySelectorAll(
      ".abi-sv-mapfeat, .abi-sv-table tbody tr",
    )) {
      node.classList.toggle(
        "abi-sv-selected",
        id !== null && node.dataset.feature === id,
      );
    }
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
    } else {
      const summary = [`${fmt(data.length)} bp`, data.topology];
      if (this.features.length)
        summary.push("click a feature to see its details and translation");
      this.detailEl.textContent = summary.join(" · ");
    }
    this.copyDnaBtn.hidden = !feature;
    this.copyProteinBtn.hidden = !feature?.translation;
    const hit = this.selRange ? null : this.hits[this.hitIndex];
    this.addBtn.hidden = !(this.editable && (this.selRange || hit));
    this.editBtn.hidden = !(this.editable && feature);
    this.deleteBtn.hidden = !(this.editable && feature);
    this.selEl.textContent = this.selRange
      ? `Selected ${fmt(this.selRange[0])}–${fmt(this.selRange[1])} · ${fmt(this.selRange[1] - this.selRange[0] + 1)} bp`
      : hit
        ? `Match ${fmt(hit[0])}–${fmt(hit[1])} · ${directionArrow(hit[2])} ${matchStrandText(hit[2])}`
        : "";
    this.copyBtn.textContent = this.selRange
      ? "Copy selection"
      : "Copy sequence";
    delete this.copyBtn.dataset.label;
  }

  positionOf(node, offset) {
    const holder = node.nodeType === Node.TEXT_NODE ? node.parentElement : node;
    const bases = holder?.closest?.(".abi-sv-bases");
    if (!bases || !this.seqEl.contains(bases)) return null;
    const start = Number(bases.dataset.start);
    return node.nodeType === Node.TEXT_NODE
      ? start + offset
      : start + (offset > 0 ? bases.textContent.length : 0);
  }

  onSelectionChange() {
    if (!this.data) return;
    const selection = document.getSelection();
    let range = null;
    if (selection && selection.rangeCount && !selection.isCollapsed) {
      const picked = selection.getRangeAt(0);
      const from = this.positionOf(picked.startContainer, picked.startOffset);
      const to = this.positionOf(picked.endContainer, picked.endOffset);
      if (from !== null && to !== null && to > from) range = [from, to - 1];
    }
    const changed =
      (range === null) !== (this.selRange === null) ||
      (range &&
        (range[0] !== this.selRange[0] || range[1] !== this.selRange[1]));
    if (!changed) return;
    this.selRange = range;
    this.updateStatus();
  }

  // ---- find ---------------------------------------------------------------

  runFind() {
    if (!this.data) return;
    const query = this.findInput.value.trim();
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
    this.hitIndex = -1;
    this.featureHitIndex = -1;
    if (!query) this.findCount.textContent = "";
    else if (this.hits.length)
      this.findCount.textContent = `${fmt(this.hits.length)} match${this.hits.length === 1 ? "" : "es"} · both strands`;
    else if (this.featureHits.length)
      this.findCount.textContent = `${this.featureHits.length} feature${this.featureHits.length === 1 ? "" : "s"}`;
    else this.findCount.textContent = query.length < 2 ? "" : "No matches";
    this.renderSequence(true);
    this.updateStatus();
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
      if (this.selected?.id !== feature.id) this.selectFeature(feature.id);
      else this.scrollToPosition(feature.start);
      this.findCount.textContent = `${this.featureHitIndex + 1} of ${count} feature${count === 1 ? "" : "s"}`;
    }
  }

  // ---- editing ------------------------------------------------------------

  sendEdit(request) {
    if (!this.editable || !this.setTrigger) return;
    this.setTrigger("edit_feature", { ...request, nonce: Date.now() });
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

  // A feature's menu, a match's, or the selected bases', at a point in the
  // page.
  openMenu(clientX, clientY, feature, hitIndex = null) {
    if (!this.editable) return false;
    const items = [];
    const head = el("div", "abi-tv-menu-head");
    const add = (label, note, action, extra = "", disabled = false) => {
      const item = el("button", `abi-tv-menu-item ${extra}`.trim());
      item.type = "button";
      item.disabled = disabled;
      item.setAttribute("role", "menuitem");
      item.append(el("span", "", label), el("span", "abi-tv-menu-note", note));
      item.addEventListener("click", () => {
        this.closeMenu();
        action();
      });
      items.push(item);
    };
    if (feature) {
      head.append(
        el("div", "abi-sv-menu-title", feature.name),
        el(
          "div",
          "abi-sv-menu-sub",
          `${feature.type.replaceAll("_", " ")} · ${locationText(feature)} · ${directionText(feature.strand)}`,
        ),
      );
      add("Edit…", "name, type, direction, location", () =>
        this.sendEdit({ action: "edit", id: feature.id }),
      );
      add("Copy its sequence", `${fmt(feature.length)} bp`, () =>
        copyText(this.featureDna(feature)),
      );
      if (feature.translation)
        add("Copy protein", `${fmt(feature.translation.amino_acids)} aa`, () =>
          copyText(feature.translation.protein.replace(/\*$/, "")),
        );
      items.push(el("div", "abi-tv-menu-rule"));
      add(
        "Delete",
        "Undo puts it back",
        () => this.sendEdit({ action: "delete", id: feature.id }),
        "abi-sv-danger",
      );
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
      add("Copy match", "5′→3′ as found", () => {
        const bases = this.data.sequence.slice(start - 1, end);
        copyText(strand === -1 ? reverseComplement(bases) : bases);
      });
    } else if (this.selRange) {
      const [start, end] = this.selRange;
      head.append(
        el("div", "abi-sv-menu-title", `Selected ${fmt(start)}–${fmt(end)}`),
        el("div", "abi-sv-menu-sub", `${fmt(end - start + 1)} bp`),
      );
      add("Add feature from selection", "", () => this.requestAdd());
      add("Copy selection", "", () =>
        copyText(this.data.sequence.slice(start - 1, end)),
      );
      // Features under the selected bases can be deleted from here too.
      const under = this.features.filter((item) =>
        item.parts.some(([a, b]) => a <= end && b >= start),
      );
      if (under.length) items.push(el("div", "abi-tv-menu-rule"));
      for (const item of under.slice(0, MENU_FEATURES))
        add(
          `Delete ${item.name}`,
          `${item.type.replaceAll("_", " ")} · ${locationText(item)}`,
          () => this.sendEdit({ action: "delete", id: item.id }),
          "abi-sv-danger",
        );
      if (under.length > 1)
        add(
          `Delete all ${under.length} here`,
          "Undo puts them back",
          () =>
            this.sendEdit({
              action: "delete",
              ids: under.map((item) => item.id),
            }),
          "abi-sv-danger",
        );
    } else {
      return false;
    }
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
    return true;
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
      if (!holder || !this.root.contains(holder)) return false;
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
    this.listen(this.mapEl, "click", (event) => {
      if (featureClick(event) || !this.data) return;
      const svgEl = this.mapEl.querySelector("svg");
      if (!svgEl) return;
      const box = svgEl.getBoundingClientRect();
      const viewBox = svgEl.viewBox.baseVal;
      const x = ((event.clientX - box.left) / box.width) * viewBox.width;
      const y = ((event.clientY - box.top) / box.height) * viewBox.height;
      let fraction;
      if (this.showsCircularMap()) {
        const distance = Math.hypot(x - CIRCLE.cx, y - CIRCLE.cy);
        if (distance < 70 || distance > CIRCLE.r + 30) return;
        const angle = Math.atan2(y - CIRCLE.cy, x - CIRCLE.cx) + Math.PI / 2;
        fraction = ((angle + 2 * Math.PI) % (2 * Math.PI)) / (2 * Math.PI);
      } else {
        fraction = (x - LINEAR.margin) / (LINEAR.width - 2 * LINEAR.margin);
      }
      this.scrollToPosition(
        clamp(Math.round(fraction * this.data.length) + 1, 1, this.shownLength),
      );
    });
    this.listen(this.tableBody, "click", featureClick);
    this.listen(this.tableBody, "keydown", (event) => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        featureClick(event);
      }
    });
    this.listen(this.seqEl, "click", (event) => {
      if (document.getSelection()?.isCollapsed !== false) featureClick(event);
    });
    this.listen(
      this.seqEl,
      "scroll",
      () => {
        this.closeMenu();
        this.updateViewRange();
      },
      { passive: true },
    );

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
        this.stepFind(event.shiftKey ? -1 : 1);
      } else if (event.key === "Escape") {
        this.findInput.value = "";
        this.runFind();
      }
    });

    this.listen(this.copyBtn, "click", () => {
      if (!this.data) return;
      const text = this.selRange
        ? this.data.sequence.slice(this.selRange[0] - 1, this.selRange[1])
        : this.data.sequence;
      this.copy(text, this.copyBtn);
    });
    this.listen(this.copyFastaBtn, "click", () => {
      if (!this.data) return;
      this.copy(
        `>${this.data.name}\n${this.data.sequence}\n`,
        this.copyFastaBtn,
      );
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
      if (this.selected)
        this.sendEdit({ action: "edit", id: this.selected.id });
    });
    this.listen(this.deleteBtn, "click", () => {
      if (this.selected)
        this.sendEdit({ action: "delete", id: this.selected.id });
    });

    // Right-click a feature for its menu, or the selected bases for theirs.
    const contextMenu = (event) => {
      if (!this.editable || !this.data) return;
      const holder = event.target.closest?.("[data-feature]");
      const feature = holder
        ? this.features.find(
            (item) => item.id === Number(holder.dataset.feature),
          )
        : null;
      // Inside the selected bases, the selection's menu; on a search match
      // elsewhere, the match's.
      let hit = null;
      if (!feature && this.seqEl.contains(event.target)) {
        const position = this.positionAt(
          event.target,
          event.clientX,
          event.clientY,
        );
        const inSelection =
          this.selRange &&
          position !== null &&
          position >= this.selRange[0] &&
          position <= this.selRange[1];
        if (!inSelection) hit = this.hitAt(position);
      }
      if (
        !feature &&
        hit === null &&
        !(this.selRange && this.seqEl.contains(event.target))
      )
        return;
      if (this.openMenu(event.clientX, event.clientY, feature, hit))
        event.preventDefault();
    };
    this.listen(this.seqEl, "contextmenu", contextMenu);
    this.listen(this.mapEl, "contextmenu", contextMenu);
    this.listen(this.seqEl, "keydown", (event) => {
      if (
        event.key !== "ContextMenu" &&
        !(event.shiftKey && event.key === "F10")
      )
        return;
      const box = this.seqEl.getBoundingClientRect();
      const hit =
        !this.selected && !this.selRange && this.hits[this.hitIndex]
          ? this.hitIndex
          : null;
      if (this.openMenu(box.left + 24, box.top + 24, this.selected, hit))
        event.preventDefault();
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

    this.listen(document, "selectionchange", () => this.onSelectionChange());
    this.listen(document, "copy", (event) => {
      if (!this.data || !this.selRange) return;
      event.clipboardData.setData(
        "text/plain",
        this.data.sequence.slice(this.selRange[0] - 1, this.selRange[1]),
      );
      event.preventDefault();
    });

    this.resizeObserver = new ResizeObserver(() => {
      if (this.data) this.renderSequence(false);
    });
    this.resizeObserver.observe(this.seqEl);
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
