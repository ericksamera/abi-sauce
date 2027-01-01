// What abi-sauce's viewers share: small helpers and constants. Python puts this
// script before each viewer's own (abi_sauce/viewer_frontend.py), so every name
// here is top-level in all of them: don't declare it again there.

// The gap a viewer leaves under itself when it fills the window; app.py trims
// Streamlit's padding under the last element to match.
const FILL_GAP = 12;

// The least height of a bottom pane.
const MIN_BOTTOM_HEIGHT = 96;

// A Mac's Control-click is a right-click.
const IS_MAC = /Mac|iPhone|iPad/.test(
  navigator.platform || navigator.userAgent || "",
);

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

const clamp = (value, lo, hi) => Math.max(lo, Math.min(hi, value));

const fmt = (number) => number.toLocaleString("en-US");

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

function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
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
