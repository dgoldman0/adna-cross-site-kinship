"""Update and check the standalone Study 82 comparison chart."""

import json
import re
from collections import defaultdict
from pathlib import Path

from playwright.sync_api import sync_playwright
from verify import index, rows

FOLDER = Path(__file__).resolve().parent / "figures"
PAGE = FOLDER / "phase.html"


def refresh():
    book = defaultdict(dict)
    for prefix in ("", "phase_"):
        errors = index(rows(prefix+"limits"), "set gap view target method")
        for r in rows(prefix+"performance"):
            if r["history"] != "turnover" or r["target"] != "corridor":
                continue
            bank, gap, view, model = [r[k] for k in ("set", "gap", "view", "method")]
            e = errors[bank, gap, view, "corridor", model]
            book[bank+gap].setdefault(view, {})[model] = [int(r["hits"]), int(e["any_error"])]
        for r in rows(prefix+"contrasts"):
            if r["target"] == "corridor":
                key = r["method"]+"/"+r["baseline"]
                book[r["set"]+r["gap"]][r["view"]][key] = [float(r[k]) for k in ("gain", "low", "high")]
    assert len(book) == 6
    s, n = re.subn(r'(?<=<script type="application/json" id="ledger">).*?(?=</script>)',
                   json.dumps(book, separators=(",", ":"), sort_keys=True), PAGE.read_text())
    assert n == 1
    PAGE.write_text(s)


def check():
    with sync_playwright() as engine:
        browser = engine.chromium.launch()
        page = browser.new_page(viewport={"width": 1120, "height": 960}, offline=True, device_scale_factor=1.25)
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto(PAGE.as_uri())
        assert "1,380" in page.locator("#rows").inner_text()
        page.locator("main").screenshot(path=FOLDER / "phase.png")
        for w in [1120, 375]:
            page.set_viewport_size(dict(width=w, height=900))
            for i in range(6):
                for j in range(6):
                    assert page.evaluate("""([i,j])=>{
                        document.querySelector('#setting').selectedIndex=i;
                        const c=document.querySelector('#compare');
                        c.selectedIndex=j;
                        c.dispatchEvent(new Event('change'));
                        return !/undefined|NaN/.test(document.body.innerText) &&
                            document.body.scrollWidth <= innerWidth &&
                            document.querySelectorAll('.row').length===[6,4,4,4,3,3][i] &&
                            Array.from(document.querySelectorAll('.bar')).every(
                                x=>parseFloat(x.style.width)>=0 && parseFloat(x.style.width)<=100)
                    }""", [i, j]), (w, i, j)
        assert not errors, errors
        browser.close()
    print("Rendered phase.png and checked 36 comparisons at two widths.")


if __name__ == "__main__":
    refresh()
    check()
