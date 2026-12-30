"""Refresh the embedded result table, check all display states, and render the default."""

import itertools
import json
import re
from collections import defaultdict
from pathlib import Path

from playwright.sync_api import sync_playwright
from verify import index

ROOT = Path(__file__).resolve().parent / "figures"
HTML = ROOT / "affinity.html"


def refresh():
    ledger = defaultdict(dict)
    key = "gap view drift target method"
    limits = index("limits", key)
    for k, v in index("performance", key + " history").items():
        g, view, d, t, m, a = k
        if d != "12":
            continue
        ledger["/".join([g, view, t, a])][m] = [
            int(v["true"]),
            int(v["hits"]),
            int(v["wrong"]),
            None if v["forced"] == "NA" else float(v["forced"]),
            int(limits[k[:-1]]["any_error"]),
        ]
    assert len(ledger) == 90
    blob = json.dumps(ledger, separators=(",", ":"), sort_keys=True)
    text = HTML.read_text()
    new, count = re.subn(r'(?<=<script id="ledger" type="application/json">).*?(?=</script>)', blob, text)
    assert count == 1
    HTML.write_text(new)


def render():
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page(
            viewport={"width": 1130, "height": 740}, device_scale_factor=1.5, offline=True
        )
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(HTML.as_uri())
        assert "131 of 1,536" in page.locator("#result").inner_text()
        page.locator("main").screenshot(path=ROOT / "affinity.png")
        assert page.locator(".focus .num").all_text_contents() == ["93.1%", "8.5%"]
        for width in [1130, 375]:
            page.set_viewport_size(dict(width=width, height=760))
            sizes = page.evaluate(
                """() => Array.from(document.querySelectorAll('select')).map(x=>x.length)"""
            )
            assert sizes == [5, 3, 3, 2]
            for ids in itertools.product(*(range(n) for n in sizes)):
                ok = page.evaluate(
                    """ids=>{
                 const selects=Array.from(document.querySelectorAll('select'));
                 selects.forEach((e,i)=>e.selectedIndex=ids[i]);
                 selects[0].dispatchEvent(new Event('change'));
                 return document.querySelectorAll('#rows .row').length===7 &&
                    document.body.scrollWidth<=window.innerWidth &&
                    !/undefined|NaN/.test(document.body.innerText) &&
                    document.querySelectorAll('#graph circle').length===16 &&
                    (ids[0]!==2 || ids[3]!==0 || document.getElementById('heading').innerText.startsWith('0 true'));
                }""",
                    list(ids),
                )
                assert ok, (width, ids)
        assert not errors, errors
        print("90 states at desktop and mobile widths in Chromium", browser.version)
        browser.close()


if __name__ == "__main__":
    refresh()
    render()
