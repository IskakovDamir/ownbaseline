"""
Draws the animated SVGs at the top of README.md.

    python3 docs/readme/make_readme_art.py

Everything is drawn here, from docs/readme/captures.json (the terminal output
shown on iskakov.dev/ownbaseline) and from the audit table in README.md, so the
pictures can be regenerated when either changes. Needs fonttools and brotli for
the embedded font subset: pip install fonttools brotli.

The animation is CSS inside each SVG. GitHub serves README images as <img>, so
nothing in them can be clicked or scripted; the README wraps each one in a link.
With prefers-reduced-motion, or in a renderer without CSS animation, every
element is simply drawn in its final state.
"""
from __future__ import annotations

import base64
import io
import json
from html import escape
from pathlib import Path

from fontTools import subset
from fontTools.ttLib import TTFont

HERE = Path(__file__).resolve().parent
FONTS = HERE / "fonts"
OUT = HERE

# the CLI's own palette, from own_baseline/style.py
ACCENT = "#A855F7"
VOLT = "#C7F23C"
INK = "#E8E6E1"
BG = "#141418"
EDGE = "#26262C"
CHROME_INK = "#6F6B7E"
MUTED = "#3B3946"

URL = "iskakov.dev/ownbaseline"


# ------------------------------------------------------------------ fonts

def _woff2(ttf: Path, text: str) -> str:
    font = TTFont(ttf)
    opts = subset.Options()
    opts.flavor = "woff2"
    opts.layout_features = []
    opts.name_IDs = []
    opts.notdef_outline = True
    sub = subset.Subsetter(opts)
    sub.populate(text=text)
    sub.subset(font)
    buf = io.BytesIO()
    font.flavor = "woff2"
    font.save(buf)
    return base64.b64encode(buf.getvalue()).decode()


def font_css(text: str) -> str:
    chars = "".join(sorted(set(text + " ")))
    reg = _woff2(FONTS / "JetBrainsMono-Regular.ttf", chars)
    bold = _woff2(FONTS / "JetBrainsMono-Bold.ttf", chars)
    return (
        "@font-face{font-family:m;font-weight:400;"
        f"src:url(data:font/woff2;base64,{reg}) format('woff2')}}\n"
        "@font-face{font-family:m;font-weight:700;"
        f"src:url(data:font/woff2;base64,{bold}) format('woff2')}}\n"
    )


# -------------------------------------------------------------- animation

class Timeline:
    """
    One period for the whole picture. Each element that appears gets a class
    whose keyframes are at the same period with no delay, so every loop starts
    in phase; the outer group fades everything out before the loop restarts.
    """

    def __init__(self, period: float, fade: float = 0.28, rise: float = 4.0):
        self.period = period
        self.fade = fade
        self.rise = rise
        self.frames: dict[str, str] = {}

    def pct(self, t: float) -> str:
        return f"{max(0.0, min(100.0, 100.0 * t / self.period)):.3f}%"

    def appear(self, t: float, rise: float | None = None) -> str:
        t = round(t, 2)
        rise = self.rise if rise is None else rise
        name = f"a{int(t * 100)}r{int(rise * 10)}"
        if name not in self.frames:
            off = f"opacity:0;transform:translateY({rise}px)"
            self.frames[name] = (
                f"@keyframes {name}{{0%,{self.pct(t)}{{{off}}}"
                f"{self.pct(t + self.fade)}{{opacity:1;transform:none}}"
                f"100%{{opacity:1;transform:none}}}}\n"
                f".{name}{{animation:{name} {self.period}s infinite "
                f"cubic-bezier(.2,.7,.2,1)}}\n"
            )
        return name

    def pop(self, t: float) -> str:
        """Instant on, for typed characters."""
        t = round(t, 3)
        name = f"p{int(t * 1000)}"
        if name not in self.frames:
            self.frames[name] = (
                f"@keyframes {name}{{0%,{self.pct(t)}{{opacity:0}}"
                f"{self.pct(t + 0.001)},100%{{opacity:1}}}}\n"
                f".{name}{{animation:{name} {self.period}s infinite step-end}}\n"
            )
        return name

    def window(self, t0: float, t1: float) -> str:
        """Visible only between t0 and t1."""
        name = f"w{int(t0 * 100)}_{int(t1 * 100)}"
        if name not in self.frames:
            self.frames[name] = (
                f"@keyframes {name}{{0%,{self.pct(t0)}{{opacity:0}}"
                f"{self.pct(t0 + 0.001)},{self.pct(t1)}{{opacity:1}}"
                f"{self.pct(t1 + 0.001)},100%{{opacity:0}}}}\n"
                f".{name}{{animation:{name} {self.period}s infinite step-end}}\n"
            )
        return name

    def css(self, hold_until: float) -> str:
        out = "".join(self.frames.values())
        out += (
            f"@keyframes cyc{{0%,{self.pct(hold_until)}{{opacity:1}}"
            f"{self.pct(hold_until + 0.5)},100%{{opacity:0}}}}\n"
            f".cyc{{animation:cyc {self.period}s infinite}}\n"
        )
        return out


COMMON_CSS = f"""
text{{font-family:m,'JetBrains Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
white-space:pre;fill:{INK}}}
.b{{font-weight:700}}
.d{{fill-opacity:.55}}
.ac{{fill:{ACCENT}}}
.vo{{fill:{VOLT}}}
.ch{{fill:{CHROME_INK}}}
g,rect,text,path{{transform-box:fill-box}}
@keyframes blink{{0%,49%{{opacity:1}}50%,100%{{opacity:0}}}}
.blink{{animation:blink 1.06s infinite step-end}}
@keyframes nudge{{0%,84%,100%{{transform:none}}90%{{transform:translate(2px,-2px)}}}}
.nudge{{animation:nudge 3.2s infinite ease-in-out}}
@media (prefers-reduced-motion:reduce){{*{{animation:none!important}}}}
"""


def style_class(st: str) -> str:
    cls = []
    if "a" in st:
        cls.append("ac")
    if "v" in st:
        cls.append("vo")
    if "b" in st:
        cls.append("b")
    if "d" in st:
        cls.append("d")
    return " ".join(cls)


def runs(line):
    if isinstance(line, str):
        return [(line, "")]
    return [(r, "") if isinstance(r, str) else (r[0], r[1]) for r in line]


def plain(line) -> str:
    return "".join(t for t, _ in runs(line))


def text_el(x, y, s, cls="", extra=""):
    c = f' class="{cls}"' if cls else ""
    return f'<text x="{x:.2f}" y="{y:.2f}"{c}{extra}>{escape(s, quote=False)}</text>'


def asterisk(cx, cy, r, color):
    """✳, which JetBrains Mono does not carry, as eight spokes."""
    import math
    d = []
    for k in range(4):
        a = k * math.pi / 4
        dx, dy = r * math.cos(a), r * math.sin(a)
        d.append(f"M{cx - dx:.2f} {cy - dy:.2f}L{cx + dx:.2f} {cy + dy:.2f}")
    return (f'<path d="{"".join(d)}" stroke="{color}" stroke-width="{r * 0.42:.2f}" '
            f'stroke-linecap="round"/>')


def chrome(w, h_bar, left_parts, fs, pad):
    """Title bar in the site's style: prompt on the left, the link on the right."""
    y = h_bar / 2 + fs * 0.36
    out = [f'<line x1="0" y1="{h_bar}" x2="{w}" y2="{h_bar}" stroke="#FFFFFF" '
           f'stroke-opacity=".075"/>']
    right = f"{URL} ↗"
    rx = w - pad - len(right) * fs * 0.6
    out.append(text_el(rx, y, URL, "ch", f' font-size="{fs}"'))
    out.append(f'<g class="nudge">{text_el(rx + len(URL + " ") * fs * 0.6, y, "↗", "vo", f" font-size=\"{fs}\"")}</g>')
    return out, y


def frame(w, h, label, css, body):
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" '
        f'viewBox="0 0 {w} {h}" role="img" aria-label="{escape(label)}">\n'
        f"<title>{escape(label)}</title>\n<style>\n{css}</style>\n"
        f'<rect x=".5" y=".5" width="{w - 1}" height="{h - 1}" rx="10" fill="{BG}" '
        f'stroke="{EDGE}"/>\n' + "\n".join(body) + "\n</svg>\n"
    )


# ---------------------------------------------------------------- splash

def draw_splash(cap):
    W, FS, LH, PAD, BAR = 820, 14.0, 19.0, 26, 40
    CW = FS * 0.6
    tl = Timeline(period=15.0)
    body = []

    # title bar: damir@macbook ~ % iskakov, typed
    bar, by = chrome(W, BAR, None, 11.5, 18)
    body += bar
    fs_c = 11.5
    cw_c = fs_c * 0.6
    x0 = 18
    pre = "damir@macbook "
    body.append(text_el(x0, by, pre, "ch", f' font-size="{fs_c}"'))
    body.append(text_el(x0 + len(pre) * cw_c, by, "~ %", "ch b", f' font-size="{fs_c}"'))
    cmd = cap["splash_prompt"]
    cx0 = x0 + (len(pre) + 4) * cw_c
    t = 0.55
    typed_at = []
    for i, ch in enumerate(cmd):
        typed_at.append(t)
        body.append(text_el(cx0 + i * cw_c, by, ch, tl.pop(t), f' font-size="{fs_c}"'))
        t += 0.085
    enter = t + 0.25
    # caret: blinking before the command, riding along while typing, gone at enter
    for i in range(len(cmd) + 1):
        t0 = 0.0 if i == 0 else typed_at[i - 1]
        t1 = typed_at[i] if i < len(cmd) else enter
        body.append(f'<g class="{tl.window(t0, t1)}"><rect class="blink" '
                    f'x="{cx0 + i * cw_c:.2f}" y="{by - fs_c * 0.82:.2f}" '
                    f'width="{cw_c * 0.9:.2f}" height="{fs_c * 1.05:.2f}" fill="{INK}" '
                    f'fill-opacity=".8"/></g>')

    # body
    body.append('<g class="cyc">')
    y = BAR + 22 + FS
    t = enter + 0.12
    lines = cap["splash"]
    block_row = 0
    for li, line in enumerate(lines):
        rs = runs(line)
        is_block = any("█" in s for s, _ in rs)
        if is_block:
            col = 0
            for s, st in rs:
                color = VOLT if "v" in st else ACCENT
                for c in s:
                    if c == "█":
                        x = PAD + col * CW
                        delay = t + col * 0.02 + block_row * 0.035
                        body.append(
                            f'<rect class="{tl.appear(delay, rise=-6)}" x="{x:.2f}" '
                            f'y="{y - FS * 0.92:.2f}" width="{CW + 0.35:.2f}" '
                            f'height="{LH * 0.86:.2f}" fill="{color}"/>')
                    col += 1
            block_row += 1
            if block_row == 10:
                t += 10 * 0.035 + 49 * 0.02 + 0.1
        else:
            if not rs or not plain(line).strip():
                y += LH
                continue
            cls_line = tl.appear(t)
            parts = []
            col = 0
            for s, st in rs:
                stripped = s.lstrip(" ")
                col_s = col + len(s) - len(stripped)
                if "✳" in stripped:
                    parts.append(asterisk(PAD + col_s * CW + CW / 2, y - FS * 0.33,
                                          FS * 0.42, ACCENT))
                elif stripped:
                    parts.append(text_el(PAD + col_s * CW, y, stripped.rstrip(" "),
                                         style_class(st), f' font-size="{FS}"'))
                col += len(s)
            body.append(f'<g class="{cls_line}">' + "".join(parts) + "</g>")
            t += 0.07 if block_row == 0 else 0.11
        y += LH

    # the prompt comes back, waiting
    y += LH * 0.9
    pl = tl.appear(t + 0.25)
    body.append(f'<g class="{pl}">' +
                text_el(PAD, y, "~ %", "ch b", f' font-size="{FS}"') +
                f'<rect class="blink" x="{PAD + 4 * CW:.2f}" y="{y - FS * 0.82:.2f}" '
                f'width="{CW * 0.9:.2f}" height="{FS * 1.05:.2f}" fill="{INK}" '
                f'fill-opacity=".8"/>' + "</g>")
    body.append("</g>")
    H = int(y + 24)

    all_text = "".join(plain(l) for l in lines) + cmd + pre + "~%" + URL + "↗"
    css = font_css(all_text) + COMMON_CSS + tl.css(hold_until=tl.period - 1.0)
    label = ("own-baseline, the command-line splash from iskakov.dev/ownbaseline: "
             "does your score beat its own baseline? Four verbs: check, floors, "
             "primitives, verify. Click to open the page.")
    return frame(W, H, label, css, body)


# ------------------------------------------------------------- check run

def draw_check(cap):
    W, FS, LH, PAD, BAR = 820, 13.6, 17.6, 18, 40
    CW = FS * 0.6
    tl = Timeline(period=17.0, fade=0.18, rise=3.0)
    body = []

    bar, by = chrome(W, BAR, None, 11.5, 18)
    body += bar
    body.append(text_el(18, by, "a real run · seeded synthetic fixture", "ch",
                        ' font-size="11.5"'))

    body.append('<g class="cyc">')
    y = BAR + 20 + FS
    # typed command
    t = 0.5
    prompt_lines = cap["check_prompt"]
    caret_track = []
    for pi, pl in enumerate(prompt_lines):
        lead = "~ % " if pi == 0 else ""
        if lead:
            body.append(text_el(PAD, y, "~ %", "ch b", f' font-size="{FS}"'))
        start_col = len(lead) if pi == 0 else 0
        for i, ch in enumerate(pl):
            col = start_col + i
            if ch != " ":
                body.append(text_el(PAD + col * CW, y, ch, tl.pop(t), f' font-size="{FS}"'))
            caret_track.append((t, PAD + col * CW, y))
            t += 0.016 if ch != " " else 0.03
        if pi == 0:
            t += 0.15
        y += LH
    enter = t + 0.35
    # caret during typing: one rect per character would be heavy; move it per word
    prev = 0.0
    words = [c for c in caret_track if True]
    for k in range(0, len(words), 6):
        t0, x, yy = words[k]
        t1 = words[k + 6][0] if k + 6 < len(words) else enter
        body.append(f'<rect class="{tl.window(prev if k == 0 else t0, t1)}" '
                    f'x="{x + CW:.2f}" y="{yy - FS * 0.82:.2f}" width="{CW * 0.9:.2f}" '
                    f'height="{FS * 1.05:.2f}" fill="{INK}" fill-opacity=".8"/>')

    y += LH * 0.5
    t = enter + 0.45      # the bootstrap
    verdict_y = None
    for line in cap["check"]:
        rs = runs(line)
        txt = plain(line)
        if not txt.strip():
            y += LH
            t += 0.03
            continue
        if "DOES NOT CLEAR" in txt:
            verdict_y = y
        parts = []
        col = 0
        for s, st in rs:
            stripped = s.lstrip(" ")
            col_s = col + len(s) - len(stripped)
            stripped = stripped.rstrip(" ")
            if stripped:
                parts.append(text_el(PAD + col_s * CW, y, stripped, style_class(st),
                                     f' font-size="{FS}"'))
            col += len(s)
        body.append(f'<g class="{tl.appear(t)}">' + "".join(parts) + "</g>")
        y += LH
        t += 0.055
    done = t

    # the verdict line gets a marker that sweeps in after the box is drawn
    if verdict_y is not None:
        hx = PAD + 4.5 * CW
        hw = len("-> DOES NOT CLEAR (+0.0187 against +0.0479)") * CW + CW
        sw = f"sw{int(done * 100)}"
        tl.frames[sw] = (
            f"@keyframes {sw}{{0%,{tl.pct(done + 0.3)}{{transform:scaleX(0)}}"
            f"{tl.pct(done + 0.9)},100%{{transform:scaleX(1)}}}}\n"
            f".{sw}{{transform-origin:0 0;animation:{sw} {tl.period}s infinite "
            f"cubic-bezier(.2,.7,.2,1)}}\n")
        # inserted under the text
        mark = (f'<rect class="{sw}" x="{hx:.2f}" y="{verdict_y - FS * 0.95:.2f}" '
                f'width="{hw:.2f}" height="{LH:.2f}" rx="3" fill="{ACCENT}" '
                f'fill-opacity=".22"/>')
        # put the marker before the first text of the box so it sits underneath
        idx = next(i for i, b in enumerate(body) if "DOES NOT CLEAR" in b)
        body.insert(idx, mark)

    y += LH * 0.4
    body.append(f'<g class="{tl.appear(done + 0.5)}">' +
                text_el(PAD, y, "~ %", "ch b", f' font-size="{FS}"') +
                f'<rect class="blink" x="{PAD + 4 * CW:.2f}" y="{y - FS * 0.82:.2f}" '
                f'width="{CW * 0.9:.2f}" height="{FS * 1.05:.2f}" fill="{INK}" '
                f'fill-opacity=".8"/></g>')
    body.append("</g>")
    H = int(y + 22)

    all_text = ("".join(plain(l) for l in cap["check"]) + "".join(prompt_lines) +
                "~%a real run · seeded synthetic fixture" + URL + "↗")
    css = font_css(all_text) + COMMON_CSS + tl.css(hold_until=tl.period - 1.0)
    label = ("A real run of ownbaseline check on a seeded synthetic score built as "
             "0.93 times its primitive plus noise: conditional skill +0.0187 against "
             "its own floor +0.0479, DOES NOT CLEAR. Click to open iskakov.dev/ownbaseline.")
    return frame(W, H, label, css, body)


# ------------------------------------------------------------- audit chart

# README.md, "What the audit found": GSE106474, 39,505 cells, 12 stages.
# (score, primitive, registered tau_b, its floor, authors'-direction tau_b, its floor)
AUDIT = [
    ("CytoTRACE v1", "gene count",       0.653, 0.0247,  0.653, 0.0249),
    ("SCENT SR",     "PCC(x, degree)",   0.430, 0.0311, -0.430, 0.0326),
    ("ORIGINS",      "PCC(x, degree)",   0.402, 0.0247, -0.402, 0.0249),
    ("NCG †",        "PCC(x, degree)",   0.402, 0.0411,  0.402, 0.0414),
    ("dpath †",      "Shannon entropy",  0.120, 0.0411,  0.120, 0.0414),
    ("StemFinder",   "cell-cycle set",   0.098, 0.0247,  0.098, 0.0249),
    ("SLICE †",      "Shannon entropy", -0.113, 0.0479, -0.113, 0.0453),
    ("CCAT",         "PCC(x, degree)",  -0.221, 0.0115,  0.221, 0.0120),
    ("MCE",          "PCC(x, degree)",  -0.490, 0.0325,  0.490, 0.0342),
]


def _num(v, d=3):
    s = f"{abs(v):.{d}f}"
    return ("−" if v < 0 else "") + s


def draw_audit():
    W, PAD = 820, 24
    FS = 12.5
    CW = FS * 0.6
    ROW = 36
    TOP = 124
    X0, X1 = 236, 556                     # chart area
    LO, HI = -0.55, 0.70
    UNIT = (X1 - X0) / (HI - LO)
    ZX = X0 + (-LO) * UNIT
    LX = 580                              # value labels
    P = 13.0
    A0, A1 = 0.42, 0.48                   # registered -> authors'
    B0, B1 = 0.90, 0.96                   # authors' -> registered
    H = TOP + ROW * len(AUDIT) + 74
    frames = []
    body = []

    def pct(x):
        return f"{100 * x:.2f}%"

    # header
    body.append(text_el(PAD, 38, "▌", "ac", f' font-size="{FS + 1}"'))
    body.append(text_el(PAD + 2 * CW, 38, "the field audit", "ac b", f' font-size="{FS + 1}"'))
    body.append(text_el(PAD + 20 * CW, 38,
                        "GSE106474 · zebrafish · 12 stages · 39,505 cells",
                        "d", f' font-size="{FS}"'))
    # the reading, switching
    frames.append(
        # out, then in: the two readings never overlap on screen
        f"@keyframes rd1{{0%,{pct(A0)}{{opacity:1}}{pct(A0 + .02)},{pct(B0 + .03)}{{opacity:0}}"
        f"{pct(B0 + .05)},100%{{opacity:1}}}}\n"
        f"@keyframes rd2{{0%,{pct(A0 + .03)}{{opacity:0}}{pct(A0 + .05)},{pct(B0)}{{opacity:1}}"
        f"{pct(B0 + .02)},100%{{opacity:0}}}}\n"
        f".rd1{{animation:rd1 {P}s infinite ease-in-out}}"
        f".rd2{{animation:rd2 {P}s infinite ease-in-out}}\n")
    body.append(f'<g class="rd1">'
                + text_el(PAD, 64, "reading", "d", f' font-size="{FS}"')
                + text_el(PAD + 9 * CW, 64, "registered", "vo b", f' font-size="{FS}"')
                + text_el(PAD + 21 * CW, 64, "each score signed by its own correlation with stage",
                          "d", f' font-size="{FS}"') + "</g>")
    body.append(f'<g class="rd2" opacity="0">'
                + text_el(PAD, 64, "reading", "d", f' font-size="{FS}"')
                + text_el(PAD + 9 * CW, 64, "authors' direction", "vo b", f' font-size="{FS}"')
                + text_el(PAD + 29 * CW, 64, "post hoc, the polarity each paper gives",
                          "d", f' font-size="{FS}"') + "</g>")

    # axis
    y_axis_top = TOP - 16
    y_axis_bot = TOP + ROW * len(AUDIT) - 10
    for v in (-0.4, -0.2, 0.0, 0.2, 0.4, 0.6):
        x = ZX + v * UNIT
        op = ".22" if v == 0 else ".07"
        body.append(f'<line x1="{x:.2f}" y1="{y_axis_top}" x2="{x:.2f}" y2="{y_axis_bot}" '
                    f'stroke="#FFFFFF" stroke-opacity="{op}"/>')
        lab = _num(v, 1) if v else "0"
        body.append(text_el(x - len(lab) * CW * 0.85 / 2, y_axis_bot + 16, lab, "d",
                            f' font-size="{FS * 0.85:.2f}"'))
    body.append(text_el(X0, y_axis_top - 8, "Kendall τ_b after removing the score's own primitive",
                        "d", f' font-size="{FS * 0.85:.2f}"'))
    body.append(text_el(LX, y_axis_top - 8, "τ_b vs its own floor", "d",
                        f' font-size="{FS * 0.85:.2f}"'))

    for i, (name, prim, r, rf, a, af) in enumerate(AUDIT):
        yc = TOP + i * ROW + 6
        clr_r, clr_a = r > rf, a > af
        body.append(text_el(PAD, yc + 4, name, "b", f' font-size="{FS}"'))
        body.append(text_el(PAD + 13 * CW, yc + 4, prim, "d", f' font-size="{FS * 0.9:.2f}"'))

        # bar: a unit-wide rect at the zero line, scaled to the value
        k = f"r{i}"
        col_r = ACCENT if clr_r else MUTED
        col_a = ACCENT if clr_a else MUTED
        frames.append(
            f"@keyframes {k}{{0%,{pct(A0)}{{transform:scaleX({r});fill:{col_r}}}"
            f"{pct(A1)},{pct(B0)}{{transform:scaleX({a});fill:{col_a}}}"
            f"{pct(B1)},100%{{transform:scaleX({r});fill:{col_r}}}}}\n"
            f".{k}{{transform-box:view-box;transform-origin:{ZX:.2f}px {yc:.2f}px;"
            f"animation:{k} {P}s infinite cubic-bezier(.65,0,.35,1)}}\n")
        g = f"g{i}"
        d0 = 0.15 + 0.07 * i
        frames.append(
            f"@keyframes {g}{{from{{transform:scaleX(0)}}to{{transform:scaleX(1)}}}}\n"
            f".{g}{{transform-box:view-box;transform-origin:{ZX:.2f}px {yc:.2f}px;"
            f"animation:{g} .9s {d0:.2f}s both cubic-bezier(.2,.7,.2,1)}}\n")
        body.append(f'<g class="{g}"><rect class="{k}" x="{ZX:.2f}" y="{yc - 6:.2f}" '
                    f'width="{UNIT:.2f}" height="12" fill="{col_r}" '
                    f'style="transform:scaleX({r})"/></g>')

        # floor tick
        fk = f"f{i}"
        dx = (af - rf) * UNIT
        frames.append(
            f"@keyframes {fk}{{0%,{pct(A0)}{{transform:none}}"
            f"{pct(A1)},{pct(B0)}{{transform:translateX({dx:.2f}px)}}"
            f"{pct(B1)},100%{{transform:none}}}}\n"
            f".{fk}{{animation:{fk} {P}s infinite cubic-bezier(.65,0,.35,1)}}\n")
        fx = ZX + rf * UNIT
        body.append(f'<rect class="{fk}" x="{fx - 1:.2f}" y="{yc - 10:.2f}" width="2" '
                    f'height="20" fill="{VOLT}"/>')

        # labels, crossfading with the reading
        def label(v, f, ok):
            return (text_el(LX, yc + 4, f"{_num(v)} vs {f:.4f}", "" if ok else "d",
                            f' font-size="{FS}"') +
                    text_el(LX + 18 * CW, yc + 4, "clears" if ok else "below",
                            "vo b" if ok else "d", f' font-size="{FS}"'))
        body.append(f'<g class="rd1">{label(r, rf, clr_r)}</g>')
        body.append(f'<g class="rd2" opacity="0">{label(a, af, clr_a)}</g>')

    # footer
    fy = TOP + ROW * len(AUDIT) + 26
    body.append(f'<rect x="{PAD}" y="{fy - 10}" width="14" height="8" rx="1.5" fill="{ACCENT}"/>')
    body.append(text_el(PAD + 20, fy - 2, "clears its floor", "d", f' font-size="{FS * 0.9:.2f}"'))
    body.append(f'<rect x="{PAD + 160}" y="{fy - 10}" width="14" height="8" rx="1.5" fill="{MUTED}"/>')
    body.append(text_el(PAD + 180, fy - 2, "does not", "d", f' font-size="{FS * 0.9:.2f}"'))
    body.append(f'<rect x="{PAD + 268}" y="{fy - 12}" width="2" height="12" fill="{VOLT}"/>')
    body.append(text_el(PAD + 278, fy - 2, "the floor: 97.5th pct of the null at that n and rho",
                        "d", f' font-size="{FS * 0.9:.2f}"'))
    body.append(text_el(PAD, fy + 20, "six clear under each reading, four under both.  "
                        "† 3,000-cell subsample", "d", f' font-size="{FS * 0.9:.2f}"'))
    body.append(text_el(W - PAD - len(URL + " ↗") * CW * 0.9, fy + 20, URL, "ch",
                        f' font-size="{FS * 0.9:.2f}"'))
    body.append(f'<g class="nudge">' + text_el(W - PAD - CW * 0.9, fy + 20, "↗", "vo",
                                               f' font-size="{FS * 0.9:.2f}"') + "</g>")

    all_text = "".join(b for b in body)  # superset is fine for a subset
    import re
    visible = "".join(re.findall(r">([^<]+)<", all_text))
    css = font_css(visible + "0123456789.−") + COMMON_CSS + "".join(frames)
    label = ("The field audit on GSE106474: nine potency scores, Kendall tau-b after "
             "removing each score's own primitive, against its own null floor, "
             "switching between the registered reading and the authors' direction. "
             "Six clear under each reading, four under both: CytoTRACE, NCG, dpath and "
             "StemFinder.")
    return frame(W, H, label, css, body)


# ------------------------------------------------------------------ links

def draw_link(label, sub=None):
    FS = 13.0
    CW = FS * 0.6
    text = label + ("  " + sub if sub else "")
    w = int(28 + len(text) * CW + 3 * CW)
    h = 36
    y = h / 2 + FS * 0.36
    body = [text_el(14, y, label, "", f' font-size="{FS}"')]
    if sub:
        body.append(text_el(14 + (len(label) + 2) * CW, y, sub, "d", f' font-size="{FS}"'))
    body.append(f'<g class="nudge">' + text_el(14 + (len(text) + 1) * CW, y, "↗", "vo",
                                               f' font-size="{FS}"') + "</g>")
    css = font_css(text + "↗") + COMMON_CSS
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w + 8}" height="{h + 8}" '
           f'viewBox="0 0 {w + 8} {h + 8}" role="img" aria-label="{escape(text)}">'
           f"<title>{escape(text)}</title><style>{css}</style>"
           f'<g transform="translate(4 4)"><rect x=".5" y=".5" width="{w - 1}" '
           f'height="{h - 1}" rx="8" fill="{BG}" stroke="{EDGE}"/>' + "".join(body) +
           "</g></svg>\n")
    return svg


def main():
    cap = json.loads((HERE / "captures.json").read_text())
    outputs = {
        "splash.svg": draw_splash(cap),
        "check.svg": draw_check(cap),
        "audit.svg": draw_audit(),
        "link-site.svg": draw_link("iskakov.dev/ownbaseline"),
        "link-paper.svg": draw_link("the paper", "pdf, 45 pages"),
        "link-pypi.svg": draw_link("pip install own-baseline"),
    }
    for name, svg in outputs.items():
        (OUT / name).write_text(svg)
        print(f"{name:16s} {len(svg) / 1024:6.1f} KB")


if __name__ == "__main__":
    main()
