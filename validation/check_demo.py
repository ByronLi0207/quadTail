"""Check offline browser parity and presentation at desktop and mobile widths.

Run with Playwright and a local installation of Chrome:
    uv run --no-project --with playwright==1.48.0 python validation/check_demo.py
"""

import argparse
import csv
from pathlib import Path
from urllib.parse import unquote, urlsplit

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
NUMERICAL_FIELDS = (
    "log_lower", "log_upper", "log_remainder_bound", "log_relative_bound",
    "log_reference", "farebrother_log", "sampled_ray_log", "default_ray_log",
    "bach_log", "terms",
)
TEXT_FIELDS = ("tolerance_met", "status")


def local_links(page, root):
    links = page.locator("a[href]").evaluate_all(
        "(links) => links.map(link => link.getAttribute('href'))"
    )
    anchors = page.locator("[id]").evaluate_all("(nodes) => nodes.map(node => node.id)")
    resolved = 0
    for href in links:
        target = urlsplit(href)
        if target.scheme or target.netloc:
            continue
        if target.path:
            assert (root / unquote(target.path)).exists(), f"Missing local link: {href}"
        elif target.fragment:
            assert unquote(target.fragment) in anchors, f"Missing local anchor: {href}"
        resolved += 1
    return resolved


def cross_check(page, records):
    thresholds = sorted({float(row["q"]) for row in records})
    settings = sorted({(row["method"], row["max_terms"]) for row in records})
    checked = 0
    for method, budget in settings:
        page.locator("#method-select").select_option(method)
        page.locator("#budget-select").select_option(budget)
        for row in records:
            if (row["method"], row["max_terms"]) != (method, budget):
                continue
            page.locator("#threshold").evaluate(
                """(slider, i) => {
                    slider.value = String(i);
                    slider.dispatchEvent(new Event("input", {bubbles: true}));
                }""", thresholds.index(float(row["q"]))
            )
            fields = page.locator("[data-field]").evaluate_all(
                "(nodes) => Object.fromEntries(nodes.map(node => [node.dataset.field, node.dataset.value]))"
            )
            for field in NUMERICAL_FIELDS:
                if row[field] == "NA":
                    assert fields[field] == "null", (method, budget, row["q"], field)
                else:
                    assert float(fields[field]) == float(row[field]), (method, budget, row["q"], field)
            for field in TEXT_FIELDS:
                assert fields[field].lower() == row[field].lower(), (method, budget, row["q"], field)
            chart_q = page.locator("#chart").get_attribute("data-selected-threshold")
            assert float(chart_q) == float(row["q"])
            message = page.locator("#readout").inner_text()
            expected = "meeting the" if row["tolerance_met"] == "TRUE" else "missing the"
            assert expected in message and "included term" in message, message
            checked += 1
    assert checked == len(records)
    return checked


def verify_layout(page, width):
    assert page.evaluate("document.documentElement.scrollWidth === window.innerWidth")
    assert page.locator("main h1").is_visible()
    chart = page.locator("#chart")
    font, inside = chart.evaluate("""(svg) => {
        const area = svg.viewBox.baseVal;
        const labels = [...svg.querySelectorAll("text")];
        const scale = svg.getBoundingClientRect().width / area.width;
        const inside = labels.every((label) => {
            const box = label.getBBox();
            return box.x >= area.x && box.y >= area.y &&
                box.x + box.width <= area.x + area.width &&
                box.y + box.height <= area.y + area.height;
        });
        return [Math.min(...labels.map(label => parseFloat(getComputedStyle(label).fontSize))) * scale,
                inside];
    }""")
    assert inside, "An axis label extends outside the chart"
    assert font >= 12, f"Axis font is {font} px at viewport width {width}"
    chart_width = page.locator("figure.wide").evaluate("(figure) => figure.clientWidth")
    expected_width = min(920, width - 40)
    assert chart_width == expected_width, f"Figure width {chart_width}, expected {expected_width}"
    assert not page.locator(".run-details").evaluate("(details) => details.open")
    assert page.locator("nav a[href='#source']").count() == 1
    nav_rows = page.locator(".topbar a").evaluate_all(
        "(links) => [...new Set(links.map(link => Math.round(link.getBoundingClientRect().top)))]"
    )
    assert len(nav_rows) == 1, f"Navigation wrapped at {width}px"

    page.locator(".run-details summary").click()
    for table in page.locator("main table").all():
        assert table.evaluate("(node) => node.scrollWidth <= node.clientWidth + 1")
        assert table.evaluate("""(node) => {
            const edge = document.documentElement.clientWidth;
            const box = node.getBoundingClientRect();
            return box.left >= -1 && box.right <= edge + 1;
        }"""), "A table needs horizontal scrolling"
    assert page.locator("[data-field='terms']").evaluate(
        "(node) => node.previousElementSibling.textContent"
    ) == "Included mixture terms"
    page.locator(".run-details summary").click()
    return font


def inspect_demo(page, docs, assets):
    with (docs / "demo-data.csv").open(newline="") as handle:
        records = list(csv.DictReader(handle))
    url = (docs / "index.html").as_uri()
    heights = {1600: 1200, 390: 1100}
    for width, height in heights.items():
        page.set_viewport_size({"width": width, "height": height})
        page.goto(url, wait_until="networkidle")
        font = verify_layout(page, width)
        page.evaluate("window.scrollTo(0, 0)")
        if width == 1600 and assets:
            page.screenshot(path=assets / "demo.png")
            page.locator("#budget-select").select_option("8")
            assert "missing the" in page.locator("#readout").inner_text()
            assert page.locator("[data-field='status']").get_attribute("data-value") == "term_limit"
            page.screenshot(path=assets / "demo_term_cap.png")
            page.locator("#budget-select").select_option("5000")
            page.locator("#method-select").select_option("ratio")
            assert "included terms" in page.locator("#readout").inner_text()
            assert page.locator("[data-field='status']").get_attribute("data-value") == "converged"
            page.screenshot(path=assets / "demo_ratio.png")
        elif width == 390:
            slider = page.locator("#threshold")
            start = int(slider.input_value())
            slider.focus()
            slider.press("ArrowRight")
            assert int(slider.input_value()) == start + 1
            if assets:
                page.screenshot(path=assets / "demo_mobile.png")
                page.locator(".run-details summary").click()
                page.locator(".run-table").scroll_into_view_if_needed()
                page.screenshot(path=assets / "demo_mobile_details.png")
        count = cross_check(page, records)
        print(f"{width}px: {count} exact package records, {font:.2f}px axes, "
              "no table or page horizontal overflow.")
    count = local_links(page, docs)
    print(f"Demo resolved {count} local links with networking disabled.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--docs", type=Path, default=ROOT / "docs")
    parser.add_argument("--assets", type=Path)
    parser.add_argument("--readme", type=Path)
    args = parser.parse_args()
    docs = args.docs.resolve()
    assets = args.assets.resolve() if args.assets else None
    if assets:
        assets.mkdir(parents=True, exist_ok=True)
    errors = []
    failures = []
    with sync_playwright() as engine:
        browser = engine.chromium.launch(channel="chrome", headless=True,
            args=["--disable-crash-reporter", "--disable-breakpad"])
        page = browser.new_page(offline=True)
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("requestfailed", lambda request: failures.append(request.url))
        inspect_demo(page, docs, assets)
        if args.readme:
            page.set_viewport_size({"width": 1600, "height": 1200})
            page.goto(args.readme.resolve().as_uri(), wait_until="networkidle")
            assert page.locator('img[src$="hero.png"]').evaluate(
                "(image) => image.complete && image.naturalWidth > 0")
            count = local_links(page, docs.parent)
            print(f"README loaded the hero and resolved {count} local links.")
            if assets:
                page.screenshot(path=assets / "readme.png")
        browser.close()
    assert not errors, errors
    assert not failures, failures
    print("Browser check passed with no JavaScript or resource errors.")


if __name__ == "__main__":
    main()
