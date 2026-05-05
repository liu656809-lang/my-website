from __future__ import annotations

import re
import shutil
from pathlib import Path

import main


BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "static_site"


ROUTES = [
    ("/", "index.html"),
    ("/module/upload", "module/upload/index.html"),
    ("/module/qc", "module/qc/index.html"),
    ("/module/integration", "module/integration/index.html"),
    ("/module/annotation", "module/annotation/index.html"),
    ("/module/multiomics", "module/multiomics/index.html"),
    ("/module/scoring", "module/scoring/index.html"),
    ("/module/visualization", "module/visualization/index.html"),
    ("/module/validation", "module/validation/index.html"),
]


def relative_prefix(path: Path) -> str:
    rel_parent = path.parent.relative_to(OUT_DIR)
    depth = 0 if str(rel_parent) == "." else len(rel_parent.parts)
    return "../" * depth


def patch_html(html: str, path: Path) -> str:
    prefix = relative_prefix(path)
    replacements = {
        'href="/"': f'href="{prefix}index.html"',
        'href="/module/upload"': f'href="{prefix}module/upload/index.html"',
        'href="/module/qc"': f'href="{prefix}module/qc/index.html"',
        'href="/module/integration"': f'href="{prefix}module/integration/index.html"',
        'href="/module/annotation"': f'href="{prefix}module/annotation/index.html"',
        'href="/module/multiomics"': f'href="{prefix}module/multiomics/index.html"',
        'href="/module/scoring"': f'href="{prefix}module/scoring/index.html"',
        'href="/module/visualization"': f'href="{prefix}module/visualization/index.html"',
        'href="/module/validation"': f'href="{prefix}module/validation/index.html"',
        'href="/download/report"': f'href="{prefix}reports/hpv_platform_report.md"',
        'href="/download/candidates"': f'href="{prefix}reports/high_risk_candidates.csv"',
        'href="/reports/hpv_platform_report.md"': f'href="{prefix}reports/hpv_platform_report.md"',
        'href="/reports/high_risk_candidates.csv"': f'href="{prefix}reports/high_risk_candidates.csv"',
        "fetch(\"/api/status\")": "Promise.resolve({json: () => Promise.resolve({message: '静态展示版已载入', time: new Date().toLocaleTimeString()})})",
        "fetch('/api/status')": "Promise.resolve({json: () => Promise.resolve({message: '静态展示版已载入', time: new Date().toLocaleTimeString()})})",
    }
    for old, new in replacements.items():
        html = html.replace(old, new)
    html = re.sub(r'href="http://127\.0\.0\.1:5001([^"]*)"', r'href="\1"', html)
    html = re.sub(r'href="/event/([^"]+)"', rf'href="{prefix}event/\1/index.html"', html)
    return html


def write_page(path: Path, html: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(patch_html(html, path), encoding="utf-8")


def export() -> None:
    if OUT_DIR.exists():
        shutil.rmtree(OUT_DIR)
    OUT_DIR.mkdir(parents=True)

    client = main.app.test_client()
    rows = main.scored_rows(main.load_events())
    main.build_report(rows)
    main.build_candidates_csv([row for row in rows if float(row["score"]) >= 65])

    for route, filename in ROUTES:
        response = client.get(route)
        if response.status_code != 200:
            raise RuntimeError(f"Failed to export {route}: {response.status_code}")
        write_page(OUT_DIR / filename, response.get_data(as_text=True))

    for row in rows:
        route = f"/event/{row['event_id']}"
        response = client.get(route)
        if response.status_code == 200:
            write_page(OUT_DIR / "event" / row["event_id"] / "index.html", response.get_data(as_text=True))

    reports_dir = OUT_DIR / "reports"
    reports_dir.mkdir(exist_ok=True)
    for name in ["hpv_platform_report.md", "high_risk_candidates.csv"]:
        src = main.REPORT_DIR / name
        if src.exists():
            shutil.copy2(src, reports_dir / name)

    (OUT_DIR / "README_STATIC.txt").write_text(
        "这是 HPV 整合位点智能评分平台的静态展示版。\n"
        "上传整个 static_site 文件夹到 Netlify、GitHub Pages 或任意静态网站托管平台即可获得公网链接。\n"
        "本版本不需要 Python/Flask 服务器。\n",
        encoding="utf-8",
    )
    print(f"Exported static site to: {OUT_DIR}")


if __name__ == "__main__":
    export()
