"""Optional offline browser checks. Requires Playwright and its Chromium browser."""

from pathlib import Path
from playwright.sync_api import sync_playwright

from snapshot import HERE, check

if __name__ == "__main__":
    target = HERE / "outputs/explorer.html"
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True, timeout=15000)
        for size in (1390, 390, 330):
            page = browser.new_page(viewport=dict(width=size, height=930), offline=True)
            errors = []
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.goto(target.resolve().as_uri())

            def count(expected):
                n = int(page.inner_text("#count").split()[0].replace(",", ""))
                check(n == expected, (size, n, expected))
                check(page.evaluate("document.documentElement.scrollWidth") <= size, "Overflow")

            count(2615)
            page.click("#next")
            check(page.inner_text("#page").startswith("26"), "Pagination")
            page.click("#prev")
            check(page.is_disabled("#prev"), "First page")
            page.select_option("#scope", "all")
            count(8759)
            page.select_option("#method", "exact")
            count(3583)
            page.click("#reset")
            page.select_option("#time", "missing")
            count(15)
            for button, expected in (("both", 11), ("new", 342), ("missingScore", 243),
                                     ("east", 350), ("guam", 3), ("levant", 5)):
                page.click("#" + button)
                count(expected)
            page.click("#reset")
            page.fill("#search", "Yehud Soqotra")
            count(36)
            page.fill("#search", "Karnut Hasanlu I4232")
            count(1)
            page.evaluate("window.scrollTo(0, 0)")
            page.screenshot(path=Path("work") / f"explorer-{size}.png")
            page.fill("#search", "not a real site")
            count(0)
            check(not errors, errors)
            print("Checked offline controls at", size, "pixels")
            page.close()
        browser.close()
