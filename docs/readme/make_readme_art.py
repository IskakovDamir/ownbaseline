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
import sys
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
    font.recalcTimestamp = False      # same input, same bytes: no churn in the diff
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

def draw_splash(cap, phone=False):
    if phone:
        W, FS, LH, PAD, BAR = 400, 14.0, 19.0, 18, 40
    else:
        W, FS, LH, PAD, BAR = 820, 14.0, 19.0, 26, 40
    CW = FS * 0.6
    lines = cap["splash_phone" if phone else "splash"]
    # block letters are rects, so on a phone they shrink to fit 47 columns
    BCW = min(CW, (W - 2 * PAD) / 47)
    BK = BCW / CW
    tl = Timeline(period=15.0)
    body = []

    # title bar: damir@macbook ~ % iskakov, typed
    bar, by = chrome(W, BAR, None, 11.5, 18)
    body += bar
    fs_c = 11.5
    cw_c = fs_c * 0.6
    x0 = 18
    pre = "" if phone else "damir@macbook "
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
                        x = PAD + col * BCW
                        delay = t + col * 0.02 + block_row * 0.035
                        body.append(
                            f'<rect class="{tl.appear(delay, rise=-6)}" x="{x:.2f}" '
                            f'y="{y - FS * 0.92:.2f}" width="{BCW + 0.35:.2f}" '
                            f'height="{LH * 0.86 * BK:.2f}" fill="{color}"/>')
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
        y += LH * (BK if is_block else 1)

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
             "does your score beat its own baseline? Five verbs: check, requirements, "
             "floors, primitives, verify. Click to open the page.")
    return frame(W, H, label, css, body)


# ------------------------------------------------------------- check run

def boxed(cap):
    """The phone run: the same report, reflowed inside a 44-column box."""
    inner = 42
    out = []
    for line in cap["check_phone"]:
        if line == "@top":
            # the title runs of the captured box, so no name is written into code
            # (tests/test_cli.py keeps the author in own_baseline/__init__.py only)
            head = cap["check"][0][:4]
            n = len(plain(head))
            out.append(head + [" " + "─" * (inner - n) + "╮"])
            continue
        if line == "@bottom":
            out.append([["╰" + "─" * inner + "╯", "a"]])
            continue
        if line == "@after":
            continue
        rs = [[t, st] if st else t for t, st in runs(line)] if line else []
        n = len(plain(line)) if line else 0
        assert n <= inner, (n, plain(line))
        out.append([["│", "a"]] + rs + [" " * (inner - n), ["│", "a"]])
    return out + [[], "wrote report.json"]


def draw_check(cap, phone=False):
    if phone:
        W, FS, LH, PAD, BAR = 400, 13.0, 17.0, 16, 40
    else:
        W, FS, LH, PAD, BAR = 820, 13.6, 17.6, 18, 40
    CW = FS * 0.6
    report = boxed(cap) if phone else cap["check"]
    tl = Timeline(period=17.0, fade=0.18, rise=3.0)
    body = []

    bar, by = chrome(W, BAR, None, 11.5, 18)
    body += bar
    chrome_left = "a real run" if phone else "a real run · seeded synthetic fixture"
    body.append(text_el(18, by, chrome_left, "ch", ' font-size="11.5"'))

    body.append('<g class="cyc">')
    y = BAR + 20 + FS
    # typed command
    t = 0.5
    prompt_lines = cap["check_prompt_phone" if phone else "check_prompt"]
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
    for line in report:
        rs = runs(line)
        txt = plain(line)
        if not txt.strip():
            y += LH
            t += 0.03
            continue
        # the verdict gets a marker that sweeps in under it once the box is drawn
        for key in ("-> DOES NOT CLEAR", "(+0.0187 against"):
            if key in txt and "VERDICT" not in txt:
                seg = txt[txt.index(key):].split("│")[0].rstrip()
                hx = PAD + (txt.index(key) - 0.5) * CW
                body.append(f'<rect class="__SW__" x="{hx:.2f}" y="{y - FS * 0.95:.2f}" '
                            f'width="{(len(seg) + 1) * CW:.2f}" height="{LH:.2f}" rx="3" '
                            f'fill="{ACCENT}" fill-opacity=".22"/>')
                break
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

    sw = f"sw{int(done * 100)}"
    tl.frames[sw] = (
        f"@keyframes {sw}{{0%,{tl.pct(done + 0.3)}{{transform:scaleX(0)}}"
        f"{tl.pct(done + 0.9)},100%{{transform:scaleX(1)}}}}\n"
        f".{sw}{{transform-origin:0 0;animation:{sw} {tl.period}s infinite "
        f"cubic-bezier(.2,.7,.2,1)}}\n")
    body = [b.replace("__SW__", sw) for b in body]

    y += LH * 0.4
    body.append(f'<g class="{tl.appear(done + 0.5)}">' +
                text_el(PAD, y, "~ %", "ch b", f' font-size="{FS}"') +
                f'<rect class="blink" x="{PAD + 4 * CW:.2f}" y="{y - FS * 0.82:.2f}" '
                f'width="{CW * 0.9:.2f}" height="{FS * 1.05:.2f}" fill="{INK}" '
                f'fill-opacity=".8"/></g>')
    body.append("</g>")
    H = int(y + 22)

    all_text = ("".join(plain(l) for l in report) + "".join(prompt_lines) +
                "~%" + chrome_left + URL + "↗")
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


def draw_audit(phone=False):
    if phone:
        # one row is a name line with the value on the right, and the bar below it
        W, PAD, FS, ROW, TOP = 400, 18, 12.0, 58, 156
        X0, X1 = 18, 382
    else:
        W, PAD, FS, ROW, TOP = 820, 24, 12.5, 36, 124
        X0, X1 = 236, 556                 # chart area
    CW = FS * 0.6
    LO, HI = -0.55, 0.70
    UNIT = (X1 - X0) / (HI - LO)
    ZX = X0 + (-LO) * UNIT
    LX = 580                              # value labels
    P = 13.0
    A0, A1 = 0.42, 0.48                   # registered -> authors'
    B0, B1 = 0.90, 0.96                   # authors' -> registered
    H = TOP + ROW * len(AUDIT) + (148 if phone else 74)
    frames = []
    body = []

    def pct(x):
        return f"{100 * x:.2f}%"

    # header
    body.append(text_el(PAD, 38, "▌", "ac", f' font-size="{FS + 1}"'))
    body.append(text_el(PAD + 2 * CW, 38, "the field audit", "ac b", f' font-size="{FS + 1}"'))
    hx, hy = (PAD, 60) if phone else (PAD + 20 * CW, 38)
    body.append(text_el(hx, hy, "GSE106474 · zebrafish · 12 stages · 39,505 cells",
                        "d", f' font-size="{FS * (0.9 if phone else 1):.2f}"'))
    ry, sx, sy = (88, PAD, 106) if phone else (64, None, 64)
    # the reading, switching
    frames.append(
        # out, then in: the two readings never overlap on screen
        f"@keyframes rd1{{0%,{pct(A0)}{{opacity:1}}{pct(A0 + .02)},{pct(B0 + .03)}{{opacity:0}}"
        f"{pct(B0 + .05)},100%{{opacity:1}}}}\n"
        f"@keyframes rd2{{0%,{pct(A0 + .03)}{{opacity:0}}{pct(A0 + .05)},{pct(B0)}{{opacity:1}}"
        f"{pct(B0 + .02)},100%{{opacity:0}}}}\n"
        f".rd1{{animation:rd1 {P}s infinite ease-in-out}}"
        f".rd2{{animation:rd2 {P}s infinite ease-in-out}}\n")
    sub_r = ("signed by its own correlation with stage" if phone
             else "each score signed by its own correlation with stage")
    body.append(f'<g class="rd1">'
                + text_el(PAD, ry, "reading", "d", f' font-size="{FS}"')
                + text_el(PAD + 9 * CW, ry, "registered", "vo b", f' font-size="{FS}"')
                + text_el(sx if phone else PAD + 21 * CW, sy, sub_r, "d", f' font-size="{FS}"')
                + "</g>")
    body.append(f'<g class="rd2" opacity="0">'
                + text_el(PAD, ry, "reading", "d", f' font-size="{FS}"')
                + text_el(PAD + 9 * CW, ry, "authors' direction", "vo b", f' font-size="{FS}"')
                + text_el(sx if phone else PAD + 29 * CW, sy,
                          "post hoc, the polarity each paper gives", "d", f' font-size="{FS}"')
                + "</g>")

    # axis
    y_axis_top = TOP - 16
    y_axis_bot = TOP + ROW * len(AUDIT) - (4 if phone else 10)
    for v in (-0.4, -0.2, 0.0, 0.2, 0.4, 0.6):
        x = ZX + v * UNIT
        op = ".22" if v == 0 else ".07"
        if phone:
            # gridlines only under the bars, never through a name or a value
            for i in range(len(AUDIT)):
                yc = TOP + i * ROW + 29
                body.append(f'<line x1="{x:.2f}" y1="{yc - 10}" x2="{x:.2f}" y2="{yc + 10}" '
                            f'stroke="#FFFFFF" stroke-opacity="{op}"/>')
        else:
            body.append(f'<line x1="{x:.2f}" y1="{y_axis_top}" x2="{x:.2f}" y2="{y_axis_bot}" '
                        f'stroke="#FFFFFF" stroke-opacity="{op}"/>')
        lab = _num(v, 1) if v else "0"
        body.append(text_el(x - len(lab) * CW * 0.85 / 2, y_axis_bot + 16, lab, "d",
                            f' font-size="{FS * 0.85:.2f}"'))
    if phone:
        body.append(text_el(PAD, TOP - 26, "Kendall τ_b, own primitive removed", "d",
                            f' font-size="{FS * 0.85:.2f}"'))
        cap_r = "vs its own floor"
        body.append(text_el(W - PAD - len(cap_r) * CW * 0.85, TOP - 26, cap_r, "d",
                            f' font-size="{FS * 0.85:.2f}"'))
    else:
        body.append(text_el(X0, y_axis_top - 8,
                            "Kendall τ_b after removing the score's own primitive",
                            "d", f' font-size="{FS * 0.85:.2f}"'))
        body.append(text_el(LX, y_axis_top - 8, "τ_b vs its own floor", "d",
                            f' font-size="{FS * 0.85:.2f}"'))

    for i, (name, prim, r, rf, a, af) in enumerate(AUDIT):
        yc = TOP + i * ROW + (29 if phone else 6)
        ny = TOP + i * ROW if phone else yc + 4
        clr_r, clr_a = r > rf, a > af
        body.append(text_el(PAD, ny, name, "b", f' font-size="{FS}"'))
        # on a phone the primitive goes under the name, clear of the value
        px, py = (PAD, ny + 14) if phone else (PAD + 13 * CW, ny)
        body.append(text_el(px, py, prim, "d", f' font-size="{FS * 0.9:.2f}"'))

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
            num = f"{_num(v)} vs {f:.4f}"
            lx = W - PAD - (len(num) + 8) * CW if phone else LX
            mx = lx + (len(num) + 2) * CW if phone else LX + 18 * CW
            return (text_el(lx, ny, num, "" if ok else "d", f' font-size="{FS}"') +
                    text_el(mx, ny, "clears" if ok else "below",
                            "vo b" if ok else "d", f' font-size="{FS}"'))
        body.append(f'<g class="rd1">{label(r, rf, clr_r)}</g>')
        body.append(f'<g class="rd2" opacity="0">{label(a, af, clr_a)}</g>')

    # footer
    fy = TOP + ROW * len(AUDIT) + 26
    if phone:
        fs = f' font-size="{FS * 0.95:.2f}"'
        fy += 6
        body.append(f'<rect x="{PAD}" y="{fy - 9}" width="14" height="8" fill="{ACCENT}"/>')
        body.append(text_el(PAD + 20, fy - 1, "clears its floor", "d", fs))
        body.append(f'<rect x="{PAD + 170}" y="{fy - 9}" width="14" height="8" fill="{MUTED}"/>')
        body.append(text_el(PAD + 190, fy - 1, "does not", "d", fs))
        body.append(f'<rect x="{PAD + 6}" y="{fy + 9}" width="2" height="12" fill="{VOLT}"/>')
        body.append(text_el(PAD + 20, fy + 19, "the floor: 97.5th pct of the null", "d", fs))
        body.append(text_el(PAD + 20, fy + 36, "at that n and rho", "d", fs))
        body.append(text_el(PAD, fy + 62, "six clear under each reading, four", "d", fs))
        body.append(text_el(PAD, fy + 79, "under both.  † 3,000-cell subsample", "d", fs))
        body.append(text_el(PAD, fy + 102, URL, "ch", fs))
        body.append('<g class="nudge">' + text_el(PAD + (len(URL) + 1) * CW * 0.95, fy + 102,
                                                  "↗", "vo", fs) + "</g>")
        return _finish_audit(W, H, body, frames)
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

    return _finish_audit(W, H, body, frames)


def _finish_audit(W, H, body, frames):
    import re
    visible = "".join(re.findall(r">([^<]+)<", "".join(body)))
    css = font_css(visible + "0123456789.−") + COMMON_CSS + "".join(frames)
    label = ("The field audit on GSE106474: nine potency scores, Kendall tau-b after "
             "removing each score's own primitive, against its own null floor, "
             "switching between the registered reading and the authors' direction. "
             "Six clear under each reading, four under both: CytoTRACE, NCG, dpath and "
             "StemFinder.")
    return frame(W, H, label, css, body)


# ------------------------------------------------------ random gene sets

# experiments/specificity/results/SCORECARD.md and specificity_GSE106474.json:
# conditional skill with all four primitives removed at once ("joint CS"),
# against 1,000 random 200-gene sets residualised the same way on the same
# cells. (score, joint CS, exceeds the sets' 97.5th, clears its own floor on
# cells, holds over the 28 samples), all at raw depth. At 1,000 counts per cell
# ORIGINS loses its place and its trend, and StemFinder gains a trend.
RANDOM_ROWS = [
    ("CytoTRACE v1",  0.288, True,  True,  True),
    ("SCENT SR",      0.183, True,  True,  False),
    ("StemFinder",    0.167, True,  True,  False),
    ("ORIGINS",       0.156, True,  True,  True),
    ("NCG †",         0.148, True,  True,  True),
    ("dpath †",       0.134, True,  True,  False),
    ("SLICE †",       0.105, False, False, None),
    ("CCAT",         -0.029, False, False, None),
    ("MCE",          -0.131, False, False, None),
]
# quantiles of the 1,000 sets' joint CS on GSE106474
RANDOM_Q = {"0.025": -0.054, "0.25": -0.002, "0.5": 0.026, "0.75": 0.057, "0.975": 0.118}
# the same 97.5th percentile on the five embryo series
RANDOM_975 = [("Xenopus", "GSE113074", 0.090), ("mouse", "GSE169210", 0.105),
              ("zebrafish", "GSE223922", 0.115), ("zebrafish", "GSE106474", 0.118),
              ("zebrafish", "GSE112294", 0.136)]


def draw_random_sets(phone=False):
    if phone:
        W, PAD, FS, ROW, TOP = 400, 18, 12.0, 52, 178
        X0, X1 = 18, 382
    else:
        W, PAD, FS, ROW, TOP = 820, 24, 12.5, 30, 132
        X0, X1 = 170, 520
    CW = FS * 0.6
    LO, HI = -0.20, 0.32
    UNIT = (X1 - X0) / (HI - LO)

    def X(v):
        return X0 + (v - LO) * UNIT

    tl = Timeline(period=13.0, fade=0.3, rise=3.0)
    body = []
    fs = f' font-size="{FS}"'
    fss = f' font-size="{FS * 0.88:.2f}"'

    def grow(name, t0, t1, axis, ox, oy):
        tl.frames[name] = (
            f"@keyframes {name}{{0%,{tl.pct(t0)}{{transform:scale{axis}(0)}}"
            f"{tl.pct(t1)},100%{{transform:scale{axis}(1)}}}}\n"
            f".{name}{{transform-box:view-box;transform-origin:{ox:.2f}px {oy:.2f}px;"
            f"animation:{name} {tl.period}s infinite cubic-bezier(.2,.7,.2,1)}}\n")
        return name

    # header
    body.append(text_el(PAD, 38, "▌", "ac", f' font-size="{FS + 1}"'))
    body.append(text_el(PAD + 2 * CW, 38, "against random gene sets", "ac b",
                        f' font-size="{FS + 1}"'))
    if phone:
        body.append(text_el(PAD, 60, "GSE106474 at raw depth · four primitives removed", "d", fss))
        body.append(text_el(PAD, 86, "band: 1,000 random 200-gene sets on the", "d", fss))
        body.append(text_el(PAD, 102, "same cells, 2.5th to 97.5th percentile", "d", fss))
    else:
        body.append(text_el(PAD + 29 * CW, 38, "GSE106474 at raw depth · four primitives removed",
                            "d", fs))
        body.append(text_el(PAD, 64, "Kendall τ_b of what is left. The band: 1,000 random "
                            "200-gene sets on the same cells, 2.5th to 97.5th percentile.",
                            "d", fss))

    n = len(RANDOM_ROWS)
    if phone:
        band_top, band_bot = TOP - 6, TOP + n * ROW - 6
    else:
        band_top, band_bot = TOP - 14, TOP + n * ROW - 10

    # the band of random sets, sweeping open from its 2.5th percentile. On a
    # phone the rows interleave with text, so band and line are drawn per row.
    q = RANDOM_Q
    if phone:
        spans = [(TOP + i * ROW + 4 - 11, TOP + i * ROW + 4 + 11) for i in range(n)]
    else:
        spans = [(band_top, band_bot)]
    g_band = grow("band", 0.3, 1.2, "X", X(q["0.025"]), band_top)
    x975 = X(q["0.975"])
    g_line = grow("l975", 1.1, 1.8, "Y", x975, band_top)
    for y0, y1 in spans:
        h = y1 - y0
        body.append(f'<g class="{g_band}">'
                    f'<rect x="{X(q["0.025"]):.2f}" y="{y0}" width="{X(q["0.975"]) - X(q["0.025"]):.2f}" '
                    f'height="{h}" fill="#FFFFFF" fill-opacity=".045"/>'
                    f'<rect x="{X(q["0.25"]):.2f}" y="{y0}" width="{X(q["0.75"]) - X(q["0.25"]):.2f}" '
                    f'height="{h}" fill="#FFFFFF" fill-opacity=".06"/>'
                    f'<line x1="{X(q["0.5"]):.2f}" y1="{y0}" x2="{X(q["0.5"]):.2f}" y2="{y1}" '
                    f'stroke="#FFFFFF" stroke-opacity=".25" stroke-dasharray="2 3"/></g>')
        body.append(f'<line x1="{X(0):.2f}" y1="{y0}" x2="{X(0):.2f}" y2="{y1}" '
                    f'stroke="#FFFFFF" stroke-opacity=".16"/>')
        body.append(f'<rect class="{g_line}" x="{x975 - 1:.2f}" y="{y0}" width="2" '
                    f'height="{h}" fill="{VOLT}"/>')
    lab = "97.5th +0.118"
    ly = band_top - 8
    if phone:
        # a legend line instead of a label over the rows
        body.append(f'<g class="{tl.appear(1.6)}">'
                    f'<rect x="{PAD + 5}" y="{128 - 10}" width="2" height="12" fill="{VOLT}"/>' +
                    text_el(PAD + 18, 128, "97.5th percentile of the sets, +0.118", "", fss) +
                    "</g>")
    else:
        body.append(f'<g class="{tl.appear(1.6)}">' +
                    text_el(x975 - len(lab) * CW * 0.88 / 2, ly, lab, "vo b", fss) + "</g>")

    # column heads
    if not phone:
        hx1, hx2 = X1 + 34, X1 + 34 + 15 * CW
        body.append(text_el(hx1, ly, "beats random", "d", fss))
        body.append(text_el(hx2, ly, "holds over 28 samples", "d", fss))
    for i, (name, v, beats, clears, holds) in enumerate(RANDOM_ROWS):
        if phone:
            ny = TOP + i * ROW - 22
            yc = TOP + i * ROW + 4
        else:
            ny = yc = TOP + i * ROW
        t = 1.9 + 0.09 * i
        col = ACCENT if beats else MUTED
        body.append(text_el(PAD, ny + (0 if phone else 4), name, "b" if beats else "b d", fs))
        # lollipop from zero to the value
        x = X(v)
        stem = grow(f"st{i}", t, t + 0.55, "X", X(0), yc)
        body.append(f'<rect class="{stem}" x="{min(X(0), x):.2f}" y="{yc - 1:.2f}" '
                    f'width="{abs(x - X(0)):.2f}" height="2" fill="{col}" fill-opacity=".7"/>')
        tl_dot = tl.appear(t + 0.45, rise=0)
        body.append(f'<circle class="{tl_dot}" cx="{x:.2f}" cy="{yc:.2f}" r="5" fill="{col}"/>')
        val = f"{_num(v)}"
        cls_r = tl.appear(t + 0.55)
        if phone:
            hold = ("holds over 28 samples" if holds else "not over 28 samples") if clears \
                else "below its own floor"
            right = f"{val}  " + ("beats random" if beats else "within random")
            body.append(f'<g class="{cls_r}">' +
                        text_el(W - PAD - len(right) * CW, ny, val, "" if beats else "d", fs) +
                        text_el(W - PAD - (len(right) - len(val) - 2) * CW, ny,
                                right[len(val) + 2:], "vo b" if beats else "d", fs) +
                        text_el(PAD, ny + 14, hold, "d", fss) + "</g>")
        else:
            body.append(f'<g class="{cls_r}">' +
                        # right of the dot above the line, left of it below
                        text_el(x + (10 if v >= q["0.975"] else -10 - len(val) * CW * 0.88),
                                yc + 4,
                                val, "" if beats else "d", fss) +
                        text_el(hx1, yc + 4, "yes" if beats else "no",
                                "vo b" if beats else "d", fs) +
                        text_el(hx2, yc + 4,
                                ("yes" if holds else "no") if clears else "– below floor",
                                "vo b" if holds else "d", fs) + "</g>")

    # axis
    ay = band_bot + 16
    for v in (-0.2, -0.1, 0.0, 0.1, 0.2, 0.3):
        lab = _num(v, 1) if v else "0"
        body.append(text_el(X(v) - len(lab) * CW * 0.8 / 2, ay, lab, "d",
                            f' font-size="{FS * 0.8:.2f}"'))

    # the same line on five series
    sy = ay + (34 if phone else 30)
    t5 = 3.2
    body.append(f'<g class="{tl.appear(t5)}">' +
                text_el(PAD, sy, "the same 97.5th line on five embryo series", "d", fss) +
                "</g>")
    ty = sy + 16
    body.append(f'<line x1="{X(0.08):.2f}" y1="{ty}" x2="{X(0.15):.2f}" y2="{ty}" '
                f'stroke="#FFFFFF" stroke-opacity=".18" class="{tl.appear(t5)}"/>')
    for k, (sp, acc, v) in enumerate(RANDOM_975):
        body.append(f'<rect class="{tl.appear(t5 + 0.12 * (k + 1), rise=-4)}" '
                    f'x="{X(v) - 1:.2f}" y="{ty - 7}" width="2" height="14" fill="{VOLT}"/>')
    rng = "0.090 to 0.136: Xenopus, mouse, three zebrafish"
    if phone:
        body.append(f'<g class="{tl.appear(t5 + 0.8)}">' +
                    text_el(PAD, ty + 26, rng, "", fss) + "</g>")
        fy = ty + 56
    else:
        body.append(f'<g class="{tl.appear(t5 + 0.8)}">' +
                    text_el(X(0.15) + 14, ty + 4, rng, "", fss) + "</g>")
        fy = ty + 36
    note = "† 3,000-cell subsample · experiments/specificity/results/SCORECARD.md"
    if phone:
        body.append(text_el(PAD, fy, "† 3,000-cell subsample", "d", fss))
        body.append(text_el(PAD, fy + 17, "experiments/specificity/results", "d", fss))
        fy += 40
        body.append(text_el(PAD, fy, URL, "ch", fss))
        body.append('<g class="nudge">' + text_el(PAD + (len(URL) + 1) * CW * 0.88, fy, "↗",
                                                  "vo", fss) + "</g>")
    else:
        body.append(text_el(PAD, fy, note, "d", fss))
        body.append(text_el(W - PAD - len(URL + " ↗") * CW * 0.88, fy, URL, "ch", fss))
        body.append('<g class="nudge">' + text_el(W - PAD - CW * 0.88, fy, "↗", "vo", fss) +
                    "</g>")
    H = int(fy + 24)

    import re
    visible = "".join(re.findall(r">([^<]+)<", "".join(body)))
    css = (font_css(visible + "0123456789.−") + COMMON_CSS + tl.css(hold_until=tl.period - 1.0)
           )
    label = ("Nine potency scores against 1,000 random 200-gene sets on GSE106474, with all "
             "four primitives removed: six sit above the sets' 97.5th percentile (+0.118); "
             "of those, CytoTRACE, ORIGINS and NCG also hold over the 28 embryo samples. "
             "The same percentile is 0.090 to 0.136 on five embryo series.")
    return frame(W, H, label, css, ['<g class="cyc">'] + body + ["</g>"])


# ------------------------------------------------------- social preview

def draw_social(cap):
    """
    1280 x 640, still. GitHub shows it when the repository link is shared.
    Rasterise with: python3 docs/readme/make_readme_art.py --png
    """
    W, H, PAD = 1280, 640, 88
    rows = [l for l in cap["splash"] if any("█" in s for s, _ in runs(l))]
    CELL = 15.0
    RH = 30.0
    body = [f'<rect width="{W}" height="{H}" fill="{BG}"/>']
    y0 = 92
    for r, line in enumerate(rows):
        col = 0
        for s, st in runs(line):
            color = VOLT if "v" in st else ACCENT
            for c in s:
                if c == "█":
                    body.append(f'<rect x="{PAD + (col - 2) * CELL:.1f}" y="{y0 + r * RH:.1f}" '
                                f'width="{CELL + 0.4:.1f}" height="{RH * 0.86:.1f}" fill="{color}"/>')
                col += 1
    ty = y0 + len(rows) * RH + 70
    body.append(text_el(PAD, ty, "does your score beat its own baseline?", "b",
                        ' font-size="40"'))
    body.append(text_el(PAD, ty + 50, "a residualization test for single-cell potency scores, "
                        "and an audit of fourteen", "d", ' font-size="22"'))
    fy = H - 56
    body.append(text_el(PAD, fy, URL, "vo b", ' font-size="24"'))
    body.append(text_el(PAD + (len(URL) + 1) * 14.4, fy, "↗", "vo", ' font-size="24"'))
    right = "pip install own-baseline"
    body.append(text_el(W - PAD - len(right) * 14.4, fy, right, "d", ' font-size="24"'))
    import re
    visible = "".join(re.findall(r">([^<]+)<", "".join(body)))
    css = font_css(visible) + COMMON_CSS
    label = "own-baseline: does your score beat its own baseline?"
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
            f'viewBox="0 0 {W} {H}" role="img" aria-label="{label}"><title>{label}</title>'
            f"<style>{css}</style>" + "".join(body) + "</svg>\n")


def rasterise(svg_path: Path, png_path: Path, w: int, h: int):
    """Headless Chrome, the one renderer that handles the embedded font and CSS."""
    import subprocess
    import tempfile
    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    with tempfile.TemporaryDirectory() as d:
        page = Path(d) / "p.html"
        page.write_text(f'<html><body style="margin:0"><img src="{svg_path.as_uri()}" '
                        f'width="{w}" height="{h}"></body></html>')
        subprocess.run([chrome, "--headless=new", "--disable-gpu", "--hide-scrollbars",
                        "--force-device-scale-factor=1", f"--window-size={w},{h}",
                        f"--screenshot={png_path}", page.as_uri()],
                       check=True, capture_output=True)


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
        "splash-phone.svg": draw_splash(cap, phone=True),
        "check-phone.svg": draw_check(cap, phone=True),
        "audit-phone.svg": draw_audit(phone=True),
        "random-sets.svg": draw_random_sets(),
        "random-sets-phone.svg": draw_random_sets(phone=True),
        "social.svg": draw_social(cap),
        "link-site.svg": draw_link("iskakov.dev/ownbaseline"),
        "link-paper.svg": draw_link("the paper", "pdf, 72 pages"),
        "link-pypi.svg": draw_link("pip install own-baseline"),
    }
    for name, svg in outputs.items():
        (OUT / name).write_text(svg)
        print(f"{name:18s} {len(svg) / 1024:6.1f} KB")
    if "--png" in sys.argv:
        rasterise(OUT / "social.svg", OUT / "social-preview.png", 1280, 640)
        print("social-preview.png, upload it in Settings > General > Social preview")


if __name__ == "__main__":
    main()
