// abi-sauce figure export, shared by the trace viewer and the alignment
// viewer: the Export view panel, PNG through an offscreen canvas, and SVG
// through a recording 2D context. Each viewer's Python wrapper puts this file
// ahead of the viewer's own script, so these names are top-level there.
//
// A figure is { width, height, paint(ctx) } in CSS pixels. paint draws it with
// the viewer's own drawing code, so an export matches the screen apart from
// its size and background. The same paint goes to the preview, to a canvas
// at FIGURE_PNG_SCALE for PNG, and to FigureSvgContext for SVG.

const FIGURE_PNG_SCALE = 3;
// Browsers refuse canvases much past these; a bigger PNG is drawn smaller.
const FIGURE_MAX_SIDE = 16384;
const FIGURE_MAX_PIXELS = 120e6;
const FIGURE_PREVIEW_MAX_HEIGHT = 4000;

const figureRound = (value) => Math.round(value * 100) / 100;

const figureEscape = (text) =>
  String(text)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;");

// A file name from a title: letters, digits, spaces and . _ - only.
const figureFileStem = (text, fallback = "figure") =>
  (
    String(text || "")
      .replace(/[^\w .-]+/g, "_")
      .trim() || fallback
  ).slice(0, 90);

let figureProbe = null;

// Any CSS colour as [#rrggbb, alpha], through the browser's own parser.
function figureColour(value) {
  if (!figureProbe)
    figureProbe = document.createElement("canvas").getContext("2d");
  figureProbe.fillStyle = "#000000";
  figureProbe.fillStyle = value;
  const resolved = String(figureProbe.fillStyle);
  if (resolved.startsWith("#")) return [resolved, 1];
  const match = /rgba?\(([^)]+)\)/.exec(resolved);
  if (!match) return ["#000000", 1];
  const [r, g, b, a = "1"] = match[1].split(",").map((part) => part.trim());
  const hex = [r, g, b]
    .map((part) => Number(part).toString(16).padStart(2, "0"))
    .join("");
  return [`#${hex}`, Number(a)];
}

// "600 13px Source Code Pro, monospace" → its weight, style, size and family.
function figureFont(font) {
  const match = /^(.*?)(\d+(?:\.\d+)?)px\s+(.+)$/.exec(String(font).trim());
  if (!match) return { size: 10, family: "sans-serif", weight: "", style: "" };
  const words = match[1].trim().split(/\s+/).filter(Boolean);
  return {
    size: Number(match[2]),
    family: match[3],
    weight: words.find((word) => /^(bold|\d{3})$/.test(word)) || "",
    style: words.includes("italic") ? "italic" : "",
  };
}

// A canvas 2D context that writes SVG: the calls the viewers make, with
// letters kept as text and traces as paths, so the file edits in Illustrator
// or Inkscape. Transforms may translate and scale (not rotate).
class FigureSvgContext {
  constructor(width, height) {
    this.width = width;
    this.height = height;
    this.parts = [];
    this.defs = [];
    this.clipCount = 0;
    this.path = [];
    this.stack = [];
    this.state = {
      fillStyle: "#000000",
      strokeStyle: "#000000",
      lineWidth: 1,
      lineJoin: "miter",
      lineCap: "butt",
      globalAlpha: 1,
      font: "10px sans-serif",
      textAlign: "start",
      textBaseline: "alphabetic",
      dash: [],
      matrix: [1, 0, 0, 1, 0, 0],
      clip: null,
    };
    this.measurer = document.createElement("canvas").getContext("2d");
  }

  // Canvas properties, kept in the saved state.
  get fillStyle() {
    return this.state.fillStyle;
  }
  set fillStyle(value) {
    this.state.fillStyle = value;
  }
  get strokeStyle() {
    return this.state.strokeStyle;
  }
  set strokeStyle(value) {
    this.state.strokeStyle = value;
  }
  get lineWidth() {
    return this.state.lineWidth;
  }
  set lineWidth(value) {
    this.state.lineWidth = value;
  }
  get lineJoin() {
    return this.state.lineJoin;
  }
  set lineJoin(value) {
    this.state.lineJoin = value;
  }
  get lineCap() {
    return this.state.lineCap;
  }
  set lineCap(value) {
    this.state.lineCap = value;
  }
  get globalAlpha() {
    return this.state.globalAlpha;
  }
  set globalAlpha(value) {
    this.state.globalAlpha = value;
  }
  get font() {
    return this.state.font;
  }
  set font(value) {
    this.state.font = value;
  }
  get textAlign() {
    return this.state.textAlign;
  }
  set textAlign(value) {
    this.state.textAlign = value;
  }
  get textBaseline() {
    return this.state.textBaseline;
  }
  set textBaseline(value) {
    this.state.textBaseline = value;
  }

  save() {
    this.stack.push({
      ...this.state,
      dash: [...this.state.dash],
      matrix: [...this.state.matrix],
    });
  }

  restore() {
    if (this.stack.length) this.state = this.stack.pop();
  }

  setTransform(a, b, c, d, e, f) {
    this.state.matrix = [a, b, c, d, e, f];
  }

  translate(x, y) {
    const [a, b, c, d, e, f] = this.state.matrix;
    this.state.matrix = [a, b, c, d, e + a * x + c * y, f + b * x + d * y];
  }

  scale(sx, sy) {
    const [a, b, c, d, e, f] = this.state.matrix;
    this.state.matrix = [a * sx, b * sx, c * sy, d * sy, e, f];
  }

  setLineDash(dash) {
    this.state.dash = [...dash];
  }

  getLineDash() {
    return [...this.state.dash];
  }

  point(x, y) {
    const [a, b, c, d, e, f] = this.state.matrix;
    return [figureRound(a * x + c * y + e), figureRound(b * x + d * y + f)];
  }

  // How much the transform scales lengths (uniform scaling assumed).
  unit() {
    const [a, b] = this.state.matrix;
    return Math.hypot(a, b) || 1;
  }

  beginPath() {
    this.path = [];
  }

  moveTo(x, y) {
    const [px, py] = this.point(x, y);
    this.path.push(`M${px} ${py}`);
  }

  lineTo(x, y) {
    const [px, py] = this.point(x, y);
    this.path.push(`L${px} ${py}`);
  }

  closePath() {
    this.path.push("Z");
  }

  rect(x, y, w, h) {
    this.moveTo(x, y);
    this.lineTo(x + w, y);
    this.lineTo(x + w, y + h);
    this.lineTo(x, y + h);
    this.closePath();
  }

  arc(x, y, radius, start, end, counterclockwise = false) {
    const r = figureRound(radius * this.unit());
    const turn = 2 * Math.PI;
    // The angle swept, in the arc's own direction.
    const sweep = counterclockwise
      ? (((start - end) % turn) + turn) % turn
      : (((end - start) % turn) + turn) % turn;
    const whole = Math.abs(end - start) >= turn - 1e-6;
    const at = (angle) =>
      this.point(x + radius * Math.cos(angle), y + radius * Math.sin(angle));
    const [sx, sy] = at(start);
    this.path.push(`${this.path.length ? "L" : "M"}${sx} ${sy}`);
    if (whole) {
      const [mx, my] = at(start + Math.PI);
      const flag = counterclockwise ? 0 : 1;
      this.path.push(`A${r} ${r} 0 1 ${flag} ${mx} ${my}`);
      this.path.push(`A${r} ${r} 0 1 ${flag} ${sx} ${sy}`);
      return;
    }
    const [ex, ey] = at(end);
    const large = sweep > Math.PI ? 1 : 0;
    this.path.push(
      `A${r} ${r} 0 ${large} ${counterclockwise ? 0 : 1} ${ex} ${ey}`,
    );
  }

  roundRect(x, y, w, h, radius = 0) {
    const r = Math.max(
      0,
      Math.min(
        Array.isArray(radius) ? radius[0] || 0 : radius,
        Math.abs(w) / 2,
        Math.abs(h) / 2,
      ),
    );
    if (!r) {
      this.rect(x, y, w, h);
      return;
    }
    const s = figureRound(r * this.unit());
    const corner = (cx, cy) => {
      const [px, py] = this.point(cx, cy);
      this.path.push(`A${s} ${s} 0 0 1 ${px} ${py}`);
    };
    this.moveTo(x + r, y);
    this.lineTo(x + w - r, y);
    corner(x + w, y + r);
    this.lineTo(x + w, y + h - r);
    corner(x + w - r, y + h);
    this.lineTo(x + r, y + h);
    corner(x, y + h - r);
    this.lineTo(x, y + r);
    corner(x + r, y);
    this.closePath();
  }

  clip() {
    const id = `abi-clip-${++this.clipCount}`;
    const parent = this.state.clip
      ? ` clip-path="url(#${this.state.clip})"`
      : "";
    this.defs.push(
      `<clipPath id="${id}"${parent}><path d="${this.path.join("")}"/></clipPath>`,
    );
    this.state.clip = id;
  }

  // Paint attributes for a fill or a stroke in the current state.
  paint(kind) {
    const value =
      kind === "fill" ? this.state.fillStyle : this.state.strokeStyle;
    const colour =
      typeof value === "string"
        ? figureColour(value)
        : figureColour(value?.colour || "#000000");
    const opacity = figureRound(colour[1] * this.state.globalAlpha);
    let attrs =
      kind === "fill"
        ? ` fill="${colour[0]}"${opacity < 1 ? ` fill-opacity="${opacity}"` : ""}`
        : ` fill="none" stroke="${colour[0]}"${opacity < 1 ? ` stroke-opacity="${opacity}"` : ""} stroke-width="${figureRound(this.state.lineWidth * this.unit())}"`;
    if (kind === "stroke") {
      if (this.state.lineJoin !== "miter")
        attrs += ` stroke-linejoin="${this.state.lineJoin}"`;
      if (this.state.lineCap !== "butt")
        attrs += ` stroke-linecap="${this.state.lineCap}"`;
      if (this.state.dash.length)
        attrs += ` stroke-dasharray="${this.state.dash
          .map((part) => figureRound(part * this.unit()))
          .join(" ")}"`;
    }
    if (this.state.clip) attrs += ` clip-path="url(#${this.state.clip})"`;
    return attrs;
  }

  fill() {
    if (this.path.length)
      this.parts.push(`<path d="${this.path.join("")}"${this.paint("fill")}/>`);
  }

  stroke() {
    if (this.path.length)
      this.parts.push(
        `<path d="${this.path.join("")}"${this.paint("stroke")}/>`,
      );
  }

  box(x, y, w, h) {
    const [x0, y0] = this.point(Math.min(x, x + w), Math.min(y, y + h));
    const [x1, y1] = this.point(Math.max(x, x + w), Math.max(y, y + h));
    return `x="${x0}" y="${y0}" width="${figureRound(x1 - x0)}" height="${figureRound(y1 - y0)}"`;
  }

  fillRect(x, y, w, h) {
    if (!w || !h) return;
    this.parts.push(`<rect ${this.box(x, y, w, h)}${this.paint("fill")}/>`);
  }

  strokeRect(x, y, w, h) {
    this.parts.push(`<rect ${this.box(x, y, w, h)}${this.paint("stroke")}/>`);
  }

  // The figure has its own background; clearing has nothing to undo.
  clearRect() {}

  measureText(text) {
    this.measurer.font = this.state.font;
    return this.measurer.measureText(text);
  }

  fillText(text, x, y) {
    if (text === "" || text === null || text === undefined) return;
    const font = figureFont(this.state.font);
    const size = font.size * this.unit();
    // Baselines as offsets from the alphabetic one: editors differ in what
    // they make of dominant-baseline.
    const shift = {
      middle: 0.35,
      top: 0.8,
      hanging: 0.8,
      bottom: -0.22,
      ideographic: -0.22,
    }[this.state.textBaseline];
    const [px, py] = this.point(x, y);
    const anchor = {
      center: "middle",
      right: "end",
      end: "end",
    }[this.state.textAlign];
    let attrs = `x="${px}" y="${figureRound(py + (shift || 0) * size)}" font-family="${figureEscape(font.family)}" font-size="${figureRound(size)}"`;
    if (font.weight) attrs += ` font-weight="${font.weight}"`;
    if (font.style) attrs += ` font-style="${font.style}"`;
    if (anchor) attrs += ` text-anchor="${anchor}"`;
    this.parts.push(
      `<text ${attrs}${this.paint("fill")}>${figureEscape(text)}</text>`,
    );
  }

  // Gradients come out as their first colour.
  createLinearGradient() {
    const gradient = {
      colour: "#000000",
      addColorStop: (offset, colour) => {
        if (offset === 0) gradient.colour = colour;
      },
    };
    return gradient;
  }

  toString() {
    const w = figureRound(this.width);
    const h = figureRound(this.height);
    return (
      `<?xml version="1.0" encoding="UTF-8"?>\n` +
      `<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">\n` +
      (this.defs.length ? `<defs>${this.defs.join("")}</defs>\n` : "") +
      `${this.parts.join("\n")}\n</svg>\n`
    );
  }
}

// The scale a PNG of the figure can have: FIGURE_PNG_SCALE, or less for a
// figure too big for a canvas.
function figurePngScale(figure) {
  return Math.min(
    FIGURE_PNG_SCALE,
    FIGURE_MAX_SIDE / figure.width,
    FIGURE_MAX_SIDE / figure.height,
    Math.sqrt(FIGURE_MAX_PIXELS / (figure.width * figure.height)),
  );
}

function figureCanvas(figure, scale) {
  const canvas = document.createElement("canvas");
  canvas.width = Math.max(1, Math.round(figure.width * scale));
  canvas.height = Math.max(1, Math.round(figure.height * scale));
  const ctx = canvas.getContext("2d");
  ctx.setTransform(scale, 0, 0, scale, 0, 0);
  figure.paint(ctx);
  return canvas;
}

function figurePngBlob(figure) {
  const canvas = figureCanvas(figure, figurePngScale(figure));
  return new Promise((resolve, reject) =>
    canvas.toBlob(
      (blob) => (blob ? resolve(blob) : reject(new Error("no image"))),
      "image/png",
    ),
  );
}

function figureSvgText(figure) {
  const svg = new FigureSvgContext(figure.width, figure.height);
  figure.paint(svg);
  return svg.toString();
}

function figureSave(name, blob) {
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = name;
  document.body.appendChild(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

const FIGURE_PREFS_PREFIX = "abi-sauce.figure-export.";

function figureLoadPrefs(key) {
  try {
    const stored = JSON.parse(
      localStorage.getItem(FIGURE_PREFS_PREFIX + key) || "{}",
    );
    return stored && typeof stored === "object" ? stored : {};
  } catch {
    return {};
  }
}

function figureSavePrefs(key, options, keys) {
  try {
    const kept = {};
    for (const name of keys) kept[name] = options[name];
    localStorage.setItem(FIGURE_PREFS_PREFIX + key, JSON.stringify(kept));
  } catch {
    // Storage may be off; the choices then last as long as the page.
  }
}

// The Export view panel. spec is a list of controls:
//   { key, label, type: "choice", choices: [{ value, label, note? }] }
//   { key, label, type: "checks", choices: [{ value, label }] }  (each a boolean option)
//   { type: "range", label, unit, showIf(options) }              (options.from, options.to)
// with hidden(options) on any control or choice to leave it out. host is the
// viewer's root element. build(options)
// returns { figure, name, note? } or { error }. Choices other than the range
// are remembered per viewer (prefsKey) for next time.
class FigureExportPanel {
  constructor({ host, title, spec, options, build, prefsKey, remember }) {
    this.spec = spec;
    this.build = build;
    this.prefsKey = prefsKey;
    this.remember = remember;
    this.options = { ...options };
    const stored = figureLoadPrefs(prefsKey);
    for (const name of remember)
      if (name in stored && this.valid(name, stored[name]))
        this.options[name] = stored[name];
    this.result = null;
    this.frame = 0;
    this.status = "";

    const root = document.createElement("div");
    root.className = "abi-fx";
    // It goes on the page's body, above Streamlit's header: Streamlit's
    // theme variables come along from the viewer, as do its fonts.
    const style = getComputedStyle(host);
    for (let index = 0; index < style.length; index += 1) {
      const name = style[index];
      if (name.startsWith("--st-"))
        root.style.setProperty(name, style.getPropertyValue(name));
    }
    root.style.fontFamily = style.fontFamily;
    root.innerHTML = `
      <div class="abi-fx-dialog" role="dialog" aria-modal="true" aria-label="${figureEscape(title)}">
        <div class="abi-fx-head">
          <span class="abi-fx-title">${figureEscape(title)}</span>
          <button type="button" class="abi-tv-btn abi-fx-close" aria-label="Close">✕</button>
        </div>
        <div class="abi-fx-body">
          <form class="abi-fx-options"></form>
          <div class="abi-fx-side">
            <div class="abi-fx-preview"><canvas class="abi-fx-canvas"></canvas><p class="abi-fx-error" hidden></p></div>
            <div class="abi-fx-foot">
              <span class="abi-fx-file"></span>
              <span class="abi-tv-spacer"></span>
              <span class="abi-fx-status" role="status"></span>
              <button type="button" class="abi-tv-btn abi-fx-copy">Copy image</button>
              <button type="button" class="abi-tv-btn abi-fx-download"></button>
            </div>
          </div>
        </div>
      </div>`;
    this.root = root;
    const $ = (selector) => root.querySelector(selector);
    this.form = $(".abi-fx-options");
    this.previewEl = $(".abi-fx-preview");
    this.canvas = $(".abi-fx-canvas");
    this.errorEl = $(".abi-fx-error");
    this.fileEl = $(".abi-fx-file");
    this.statusEl = $(".abi-fx-status");
    this.copyBtn = $(".abi-fx-copy");
    this.downloadBtn = $(".abi-fx-download");

    $(".abi-fx-close").addEventListener("click", () => this.close());
    root.addEventListener("pointerdown", (event) => {
      if (event.target === root) this.close();
    });
    this.onKey = (event) => {
      if (event.key === "Escape") {
        event.preventDefault();
        event.stopPropagation();
        this.close();
      }
    };
    document.addEventListener("keydown", this.onKey, true);
    this.form.addEventListener("submit", (event) => event.preventDefault());
    this.form.addEventListener("input", () => this.readForm());
    this.form.addEventListener("change", () => this.readForm());
    this.copyBtn.addEventListener("click", () => this.copy());
    this.downloadBtn.addEventListener("click", () => this.download());
    this.onResize = () => this.requestPreview();
    window.addEventListener("resize", this.onResize);

    this.renderForm();
    document.body.appendChild(root);
    this.requestPreview();
    (root.querySelector("input:checked") || this.copyBtn).focus({
      preventScroll: true,
    });
  }

  valid(name, value) {
    const control = this.spec.find((entry) => entry.key === name);
    if (!control) return typeof value === "boolean";
    return control.choices.some((choice) => choice.value === value);
  }

  shown(entry) {
    return !(entry.hidden && entry.hidden(this.options));
  }

  renderForm() {
    const parts = [];
    for (const control of this.spec) {
      if (!this.shown(control)) continue;
      if (control.type === "range") {
        if (control.showIf && !control.showIf(this.options)) continue;
        parts.push(`
          <div class="abi-fx-range">
            <label>From <input type="number" name="from" min="1" step="1" value="${figureEscape(this.options.from ?? "")}"></label>
            <label>to <input type="number" name="to" min="1" step="1" value="${figureEscape(this.options.to ?? "")}"></label>
            <span class="abi-fx-unit">${figureEscape(control.unit || "")}</span>
          </div>`);
        continue;
      }
      const choices = control.choices.filter((choice) => this.shown(choice));
      if (!choices.length) continue;
      const items = choices
        .map((choice) => {
          const checked =
            control.type === "checks"
              ? this.options[choice.value]
              : this.options[control.key] === choice.value;
          const input =
            control.type === "checks"
              ? `<input type="checkbox" name="${choice.value}"${checked ? " checked" : ""}>`
              : `<input type="radio" name="${control.key}" value="${figureEscape(choice.value)}"${checked ? " checked" : ""}>`;
          const note = choice.note
            ? ` <span class="abi-fx-note">${figureEscape(choice.note)}</span>`
            : "";
          return `<label class="abi-fx-choice">${input}<span>${figureEscape(choice.label)}${note}</span></label>`;
        })
        .join("");
      parts.push(
        `<fieldset class="abi-fx-group"><legend>${figureEscape(control.label)}</legend>${items}</fieldset>`,
      );
    }
    this.form.innerHTML = parts.join("");
  }

  readForm() {
    const before = JSON.stringify(this.formShape());
    for (const control of this.spec) {
      if (control.type === "range") {
        for (const name of ["from", "to"]) {
          const input = this.form.elements.namedItem(name);
          if (input) this.options[name] = input.value;
        }
      } else if (control.type === "checks") {
        for (const choice of control.choices) {
          const input = this.form.elements.namedItem(choice.value);
          if (input) this.options[choice.value] = input.checked;
        }
      } else {
        const checked = this.form.querySelector(
          `input[name="${control.key}"]:checked`,
        );
        if (checked) this.options[control.key] = checked.value;
      }
    }
    figureSavePrefs(this.prefsKey, this.options, this.remember);
    // Rebuild the form only when what it shows changes (keeps focus).
    if (JSON.stringify(this.formShape()) !== before) {
      const focused = document.activeElement?.name;
      this.renderForm();
      if (focused)
        this.form.elements.namedItem(focused)?.focus?.({ preventScroll: true });
    }
    this.requestPreview();
  }

  // Which controls are on show: a range box appears and goes with a choice.
  formShape() {
    return this.spec.map((control) =>
      control.type === "range"
        ? !control.showIf || control.showIf(this.options)
        : control.choices.filter((choice) => this.shown(choice)).length,
    );
  }

  requestPreview() {
    if (this.frame) return;
    this.frame = requestAnimationFrame(() => {
      this.frame = 0;
      this.preview();
    });
  }

  preview() {
    let result;
    try {
      result = this.build(this.options);
    } catch (error) {
      result = { error: `This view can't be exported: ${error.message}` };
    }
    this.result = result;
    const svg = this.options.format === "svg";
    this.downloadBtn.textContent = svg ? "Download SVG" : "Download PNG";
    if (result.error) {
      this.canvas.hidden = true;
      this.errorEl.hidden = false;
      this.errorEl.textContent = result.error;
      this.fileEl.textContent = "";
      this.copyBtn.disabled = true;
      this.downloadBtn.disabled = true;
      return;
    }
    this.canvas.hidden = false;
    this.errorEl.hidden = true;
    this.copyBtn.disabled = false;
    this.downloadBtn.disabled = false;
    const { figure } = result;
    const room = Math.max(120, this.previewEl.clientWidth - 2);
    const scale = Math.min(
      1,
      room / figure.width,
      FIGURE_PREVIEW_MAX_HEIGHT / figure.height,
    );
    const ratio = window.devicePixelRatio || 1;
    this.canvas.style.width = `${Math.round(figure.width * scale)}px`;
    this.canvas.style.height = `${Math.round(figure.height * scale)}px`;
    this.canvas.width = Math.max(1, Math.round(figure.width * scale * ratio));
    this.canvas.height = Math.max(1, Math.round(figure.height * scale * ratio));
    const ctx = this.canvas.getContext("2d");
    ctx.setTransform(scale * ratio, 0, 0, scale * ratio, 0, 0);
    figure.paint(ctx);
    const pngScale = figurePngScale(figure);
    const size = svg
      ? `${Math.round(figure.width)} × ${Math.round(figure.height)} px, editable`
      : `${Math.round(figure.width * pngScale)} × ${Math.round(figure.height * pngScale)} px${
          pngScale < FIGURE_PNG_SCALE - 0.01
            ? ` (${pngScale.toFixed(1)}×: too big for ${FIGURE_PNG_SCALE}×)`
            : ` (${FIGURE_PNG_SCALE}×)`
        }`;
    this.fileEl.textContent = `${this.fileName()} · ${size}${result.note ? ` · ${result.note}` : ""}`;
    this.setStatus("");
  }

  fileName() {
    const stem = this.result?.name || "figure";
    return `${stem}.${this.options.format === "svg" ? "svg" : "png"}`;
  }

  setStatus(text) {
    clearTimeout(this.statusTimer);
    this.statusEl.textContent = text;
    if (text)
      this.statusTimer = setTimeout(() => {
        this.statusEl.textContent = "";
      }, 4000);
  }

  async download() {
    if (!this.result || this.result.error) return;
    const { figure } = this.result;
    try {
      if (this.options.format === "svg")
        figureSave(
          this.fileName(),
          new Blob([figureSvgText(figure)], { type: "image/svg+xml" }),
        );
      else figureSave(this.fileName(), await figurePngBlob(figure));
      this.setStatus("Downloaded");
    } catch (error) {
      this.setStatus(`Couldn't make the file: ${error.message}`);
    }
  }

  async copy() {
    if (!this.result || this.result.error) return;
    const { figure } = this.result;
    try {
      if (!navigator.clipboard?.write || typeof ClipboardItem === "undefined")
        throw new Error("unsupported");
      await navigator.clipboard.write([
        new ClipboardItem({ "image/png": figurePngBlob(figure) }),
      ]);
      this.setStatus("Copied as PNG");
    } catch {
      this.setStatus("This browser won't copy images here: use Download");
    }
  }

  close() {
    cancelAnimationFrame(this.frame);
    document.removeEventListener("keydown", this.onKey, true);
    window.removeEventListener("resize", this.onResize);
    this.root.remove();
    this.onClose?.();
  }
}
