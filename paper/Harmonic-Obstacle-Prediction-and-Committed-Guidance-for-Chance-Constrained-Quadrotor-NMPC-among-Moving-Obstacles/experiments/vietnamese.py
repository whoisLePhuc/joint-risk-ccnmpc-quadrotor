"""Figures and table rows of the Vietnamese paper (../tex_vi), made by the scripts of the English one; only the words change.

python vietnamese.py          Add a new label of figures.py or render_scene.py to WORDS; unknown labels stop the script."""
import pathlib
import re

import figures
import matplotlib.text
import render_scene

ROOT = pathlib.Path(__file__).resolve().parents[1]
WORDS = {
    "full controller": "đầy đủ", "cost discount": "chiết khấu chi phí", "no commitment": "không giữ lối đi", "no guidance": "không dẫn hướng", "constant velocity": "vận tốc không đổi",
    "no sliding mode": "không phần trượt", "no filter": "không bộ lọc", "NMPC alone": "chỉ NMPC", "fixed map": "bản đồ cố định", "random maps": "bản đồ ngẫu nhiên", "on time (%)": "đúng hạn (%)", "collision (%)": "va chạm (%)",
    "(a) without commitment: not arrived after 120 s": "(a) không giữ lối đi: sau 120 s chưa đến đích", "(b) with commitment: arrives at 42.5 s": "(b) có giữ lối đi: đến đích lúc 42.5 s",
    "(c) lateral position of the target in (a), last 30 s": "(c) vị trí ngang của điểm đích trong (a), 30 s cuối", "time (s)": "thời gian (s)",
    "fixed obstacle": "vật cản cố định", "moving obstacle": "vật cản di động", "its sweep": "vùng quét", "goal": "đích",
    "(a) oscillating obstacle": "(a) vật cản dao động", "(b) obstacle that stops and goes": "(b) vật cản dừng rồi đi", "measurement": "phép đo", "true position": "vị trí thật",
    "harmonic, $\\pm2$ st. dev.": "dao động, $\\pm2$ độ lệch chuẩn", "lateral position (m)": "vị trí ngang (m)", "oscillating": "dao động", "stop and go": "dừng rồi đi",
    "(c) error of the prediction": "(c) sai số dự đoán", "time ahead (s)": "thời gian dự báo (s)", "rms error (m)": "sai số RMS (m)",
    "(a) fixed map": "(a) bản đồ cố định", "(b) random maps": "(b) bản đồ ngẫu nhiên", "baseline": "đối chứng", "proposed": "đề xuất", "flight time (s)": "thời gian bay (s)", "arrived (%)": "đã đến đích (%)",
    "(a) corridor with fixed (grey) and moving (green) obstacles, flown path (blue)": "(a) hành lang với vật cản cố định (xám), di động (xanh lục) và đường bay (xanh lam)", "(b) vehicle and body frame": "(b) máy bay và hệ trục gắn thân",
}
ROWS = {"optimised": "tối ưu", "uniform": "chia đều", "sum": "tổng", "share": "từng phần", "yes": "có", "no": "không", "Fixed map": "Bản đồ cố định", "Random maps": "Bản đồ ngẫu nhiên", "constant velocity": "vận tốc không đổi",
        "no sliding mode": "không phần trượt", "no safety filter": "không bộ lọc", "no guidance planner": "không dẫn hướng", "cost discount": "chiết khấu chi phí"}
_set, DONE = matplotlib.text.Text.set_text, set(WORDS.values())


def set_text(self, s):
    s = "" if s is None else str(s)
    if s not in WORDS and s not in DONE and re.search(r"[A-Za-z]{3}", re.sub(r"\$.*?\$", "", s)):
        raise KeyError(f"no translation for {s!r}")
    _set(self, WORDS.get(s, s))


if __name__ == "__main__":
    matplotlib.text.Text.set_text = set_text
    figures.OUT = render_scene.OUT = ROOT / "tex_vi"
    for f in (figures.blocks, figures.example, figures.prediction, figures.arrival, render_scene.main):
        f()
    (ROOT / "tex_vi" / "quadrotor.png").unlink()      # the picture without words is shared with ../tex
    words = re.compile(r"(?<![\w\\])(" + "|".join(sorted(ROWS, key=len, reverse=True)) + r")(?!\w)")
    for n in ("tab_main.tex", "tab_contrasts.tex"):
        t = (ROOT / "tex" / n).read_text(encoding="utf-8")
        (ROOT / "tex_vi" / n).write_text(words.sub(lambda m: ROWS[m[1]], t), encoding="utf-8", newline="\n")
