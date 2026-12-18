#!/bin/sh
set -eu

guide_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
docs_dir=$(dirname -- "$guide_dir")
repo_dir=$(dirname -- "$docs_dir")
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/noisemaker-guide.XXXXXXXX")
trap 'rm -rf -- "$build_dir"' EXIT HUP INT TERM

Rscript --vanilla "$guide_dir/figures.R" "$repo_dir/studies" "$guide_dir/wb-release.csv" "$build_dir"

python3 - "$guide_dir" "$docs_dir" "$build_dir" <<'PY'
import base64
from pathlib import Path
import sys

source, docs, output = map(Path, sys.argv[1:])
proof = base64.b64encode((docs / "lean/NoisemakerML.lean").read_bytes()).decode("ascii")
guide = (source / "guide.md").read_text()
token = "@LEAN_PROOF_DOWNLOAD@"
if guide.count(token) != 1:
    raise ValueError("Expected one embedded proof download marker.")
guide = guide.replace(token, f'<a download="NoisemakerML.lean" href="data:text/plain;base64,{proof}">Download the checked Lean source</a>')
(output / "guide.md").write_text(guide)
PY

(
  cd "$build_dir"
  pandoc guide.md --from=markdown+tex_math_dollars+raw_html --standalone \
    --embed-resources --mathml --toc --toc-depth=1 \
    --template="$guide_dir/layout.html" -o noisemaker-methods.html
)
python3 - "$build_dir/noisemaker-methods.html" "$docs_dir/noisemaker-methods.html" <<'PY'
from pathlib import Path
import re
import sys

source, target = map(Path, sys.argv[1:])
pattern = r'<figcaption[^>]*>.*?</figcaption>\s*</figure>\s*<p><em>(Figure \d+\..*?)</em></p>'
html, count = re.subn(pattern, r'<figcaption>\1</figcaption>\n</figure>', source.read_text(), flags=re.S)
if count != 5:
    raise ValueError(f"Expected five figure captions, found {count}.")
target.write_text("\n".join(line.rstrip() for line in html.splitlines()) + "\n")
PY
