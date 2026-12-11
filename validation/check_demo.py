"""Check the interactive chart in offline Chrome at desktop and mobile widths.

Run with quadTail installed, Playwright, and a local installation of Chrome:
    uv run --no-project --with playwright==1.48.0 python validation/check_demo.py

Check the complete CSV and JavaScript exports separately with
Rscript --vanilla validation/build_presentation.R --verify.
"""

import argparse
import csv
import io
import math
import os
import re
import subprocess
from bisect import bisect_right
from decimal import Decimal, localcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urlsplit

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
MAX_CURVE_ERROR_LOG10 = 0.001
ENDPOINT_UNIT = Decimal("1e-12")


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


def verify_certified_decisions_link(page):
    link = page.get_by_role("link", name="the package details", exact=True)
    expected = "https://github.com/ByronLi0207/quadTail/blob/main/docs/details.md#certified-decisions"
    assert link.evaluate("(link) => link.href") == expected, "Broken Certified decisions link"


def verify_favicon(page, docs):
    icon = page.locator('head link[rel="icon"]')
    assert icon.count() == 1, "The page does not declare a favicon"
    assert icon.get_attribute("href") == "favicon.ico"
    assert (docs / "favicon.ico").read_bytes().startswith(b"\x00\x00\x01\x00")


def verify_score_kernel_heading(page):
    use_case = r"p-values for score and kernel tests"
    assert re.search(use_case, page.title(), re.I), "The title omits the use case"
    assert re.search(use_case, page.locator("h1").inner_text(), re.I), "The heading omits the use case"


def verify_own_inputs_link(page):
    browser_link = page.get_by_role("link", name="Try your own numbers", exact=True)
    browser_link.click()
    assert urlsplit(page.url).fragment == "your-test"
    assert page.locator("#own-test").is_visible()
    link = page.get_by_role("link", name="use your own inputs in R", exact=True)
    assert link.is_visible(), "The example does not link to the own-input workflow"
    link.click()
    assert urlsplit(page.url).fragment == "reproduce"
    instructions = page.locator("#reproduce + p").inner_text()
    for term in ("observed statistic", "positive weights", "degrees of freedom"):
        assert term in instructions
    assert page.locator("#r-call").is_visible()


def verify_own_inputs(page):
    cases = [
        ("1,250", "5.1, 4.9", "2, 2"),
        ("40", "1.25, 1.25", "1, 3"),
        ("3.5", "5", "1"),
        ("5000", "2", "7"),
        ("0", "2", "2"),
    ]
    with TemporaryDirectory() as work:
        source = Path(work) / "test-statistics.csv"
        with source.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["test_id", "statistic", "weights", "df"])
            for i, (q, weights, df) in enumerate(cases):
                writer.writerow([i, q, weights.replace(",", ";"), df.replace(",", ";")])
        batch = "inst/scripts/quad-tail-batch.R"
        run = subprocess.run([os.environ.get("QUADTAIL_RSCRIPT", "Rscript"), "--vanilla", batch, str(source)],
                             cwd=ROOT, capture_output=True, text=True, check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout)))
    assert len(rows) == len(cases), rows
    result = page.locator("#own-result")
    for i, ((q, weights, df), row) in enumerate(zip(cases, rows)):
        page.get_by_label("Statistic", exact=True).fill(q)
        page.get_by_label("Weights", exact=True).fill(weights)
        page.get_by_label("Degrees of freedom", exact=True).fill(df)
        page.get_by_role("button", name="Calculate", exact=True).click()
        assert result.inner_text().startswith("Upper-tail p-value ")
        assert row["test_id"] == str(i)
        browser = float(result.get_attribute("data-value"))
        lower, upper = float(row["log_lower"]), float(row["log_upper"])
        # The CLI encloses the probability. Its raw log endpoints can differ
        # from the browser's direct evaluation by floating-point roundoff.
        rounding = 5e-12
        assert upper - lower < 2e-8, row
        assert lower - rounding <= browser <= upper + rounding, (browser, row)
    page.get_by_label("Weights", exact=True).fill("2, 3")
    page.get_by_label("Degrees of freedom", exact=True).fill("1, 2")
    page.get_by_role("button", name="Calculate", exact=True).click()
    assert "enter 2, 2 for degrees of freedom" in result.inner_text()
    assert result.get_attribute("data-value") is None
    page.get_by_label("Statistic", exact=True).fill("01,250")
    page.get_by_role("button", name="Calculate", exact=True).click()
    assert "Enter a finite nonnegative statistic" in result.inner_text()
    print("Browser input matches the batch CLI for 5 weighted chi-square tests.")


def verify_table_bottom_rule(page):
    cells = page.locator(".spotlight tbody tr:last-child > *")
    borders = cells.evaluate_all("""(cells) => cells.map((cell) => {
        const style = getComputedStyle(cell);
        return [style.borderBottomStyle, parseFloat(style.borderBottomWidth)];
    })""")
    assert borders and all(border == borders[0] for border in borders), borders
    assert borders[0][0] == "solid" and borders[0][1] > 0, borders


def verify_bound_labels(page):
    left, right = page.locator("#bound-chart").evaluate("""(chart) => {
        const label = (id) => chart.querySelector(id).getBoundingClientRect();
        const target = label("#bound-scale-target");
        return [target.left - label("#bound-scale-low").right,
                label("#bound-scale-high").left - target.right];
    }""")
    assert min(left, right) >= 7, f"Target label crowds a scale endpoint: {left}, {right}"


def verify_layout(page, width):
    assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth"), width
    chart = page.locator("#chart")
    assert chart.is_visible()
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
    assert chart.evaluate("""(svg) => {
        const a = svg.querySelector('.label-y-title').getBBox();
        const b = svg.querySelector('.label-farebrother').getBBox();
        return a.x + a.width <= b.x;
    }"""), f"Y-axis title overlaps Farebrother at {width}px"
    assert font >= 12, f"Axis font is {font} px at viewport width {width}"
    verify_table_bottom_rule(page)
    details = page.locator(".run-details")
    assert not details.evaluate("(node) => node.open")
    summary = details.locator("summary")
    summary.click()
    for table in page.locator("main table").all():
        assert table.evaluate("(node) => node.scrollWidth <= node.clientWidth + 1")
        assert table.evaluate("""(node) => {
            const edge = document.documentElement.clientWidth;
            const box = node.getBoundingClientRect();
            return box.left >= -1 && box.right <= edge + 1;
        }"""), "A table needs horizontal scrolling"
    summary.click()


def closed_form_log(q):
    # Independent direct formula in decimal arithmetic, including deep finite tails.
    with localcontext() as ctx:
        ctx.prec = 60
        q = Decimal(str(q))
        a, b = Decimal("2.9"), Decimal("3")
        probability = (b * (-q / (2 * b)).exp() - a * (-q / (2 * a)).exp()) / (b - a)
        return probability.ln()


def closed_form_log10(q):
    return float(closed_form_log(q) / Decimal(10).ln())


def readout_endpoints(message):
    match = re.search(r"\[([^,]+), ([^\]]+)\]", message)
    assert match, message
    return tuple(Decimal(value) for value in match.groups())


def assert_outward(shown, raw):
    lo, hi = map(Decimal.from_float, raw)
    # Exact subtraction here must also resolve the smallest binary64 subnormal.
    with localcontext() as context:
        context.prec = 1200
        assert 0 <= lo - shown[0] < ENDPOINT_UNIT, (shown, raw)
        assert 0 <= shown[1] - hi < ENDPOINT_UNIT, (shown, raw)


def verify_interactions(page, assets):
    # Check exact directional conversion independently of the fixed demo grid.
    smallest = math.ldexp(1.0, -1074)
    values = [-0.1, 0.1, 0.0, smallest, -smallest, 1.0000000000000002]
    rendered = page.evaluate(
        "(values) => values.map(x => [endpointText(x, false), endpointText(x, true)])", values
    )
    for value, shown in zip(values, rendered):
        assert_outward(tuple(map(Decimal, shown)), (value, value))

    method = page.locator("#method-select")
    budget = page.locator("#budget-select")
    slider = page.locator("#threshold")
    readout = page.locator("#readout")
    status = page.locator("[data-field='status']")
    assert status.get_attribute("data-value") == "converged"
    assert "At q = 600," in readout.inner_text()

    dot = page.locator("#bound-dot")
    target_line = page.locator("#bound-target")
    target = float(target_line.get_attribute("x1"))
    full = float(dot.get_attribute("cx"))
    budget.select_option("8")
    assert status.get_attribute("data-value") == "term_limit"
    assert "missing the 1e-8 truncation target" in readout.inner_text()
    assert float(target_line.get_attribute("x1")) == target
    assert full < target < float(dot.get_attribute("cx"))
    if assets:
        page.screenshot(path=assets / "demo_term_cap.png")
    budget.select_option("5000")

    method.select_option("ratio")
    assert 'method = "ratio"' in page.locator("#r-call").inner_text()
    low, high = readout_endpoints(readout.inner_text())
    assert low <= closed_form_log(600) <= high
    if assets:
        page.screenshot(path=assets / "demo_endpoint_600.png")

    method.select_option("joint")
    slider.press("End")
    assert page.locator("#chart").get_attribute("data-selected-threshold") == "6000"
    low_deep, high_deep = readout_endpoints(readout.inner_text())
    assert low_deep < high_deep
    raw = tuple(float(page.locator(f"[data-field='{field}']").get_attribute("data-value"))
                for field in ("log_lower", "log_upper"))
    assert_outward((low_deep, high_deep), raw)
    if assets:
        page.screenshot(path=assets / "demo_endpoint_6000.png")
    print("Desktop controls update the term-cap result, method and selected threshold.")


def verify_reference_curve(page):
    # Reconstruct the plotted log-scale curve itself, including line interiors.
    assert page.locator("#chart polyline").count() == 1
    coordinates = page.locator('#chart polyline[data-series="reference"]').get_attribute("points")
    points = [tuple(map(float, point.split(","))) for point in coordinates.split()]
    xs, ys = zip(*points)
    ticks = page.locator("#chart [data-log10-tick]").evaluate_all(
        """(nodes) => nodes.map(node =>
            [Number(node.getAttribute('y1')), Number(node.dataset.log10Tick)])"""
    )
    (y0, f0), (y1, f1) = min(ticks), max(ticks)
    first, last = 15, 6000
    lo, hi = math.log(first), math.log(last)
    probes = [2324, first, last] + [math.exp(lo + (hi - lo) * i / 257) for i in range(1, 257)]
    gaps = []
    for q in probes:
        x = xs[0] + (xs[-1] - xs[0]) * (math.log(q) - lo) / (hi - lo)
        i = min(len(xs) - 2, bisect_right(xs, x) - 1)
        y = ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])
        drawn = f0 + (f1 - f0) * (y - y0) / (y1 - y0)
        gaps.append(abs(drawn - closed_form_log10(q)))
    max_error = max(gaps)
    assert max_error <= MAX_CURVE_ERROR_LOG10, max_error
    print(f"Reference curve differs from the closed form by at most {max_error:.8g} "
          f"log10 units across {len(probes)} probes.")


def inspect_demo(page, docs, assets):
    url = (docs / "index.html").as_uri()
    page.set_viewport_size({"width": 1280, "height": 1100})
    page.goto(url)
    verify_certified_decisions_link(page)
    verify_favicon(page, docs)
    verify_score_kernel_heading(page)
    verify_own_inputs_link(page)
    verify_reference_curve(page)
    verify_layout(page, 1280)
    if assets:
        page.evaluate("window.scrollTo(0, 0)")
        page.screenshot(path=assets / "demo.png")
    verify_interactions(page, assets)
    verify_own_inputs(page)

    page.set_viewport_size({"width": 390, "height": 1100})
    page.goto(url)
    verify_layout(page, 390)
    verify_bound_labels(page)
    slider = page.locator("#threshold")
    start = int(slider.input_value())
    slider.press("ArrowRight")
    assert int(slider.input_value()) == start + 1
    assert page.locator("#chart").get_attribute("data-selected-threshold") == "900"
    assert "At q = 900," in page.locator("#readout").inner_text()
    if assets:
        page.screenshot(path=assets / "demo_mobile.png")
    verify_bound_labels(page)
    count = local_links(page, docs)
    print(f"Demo fits desktop and mobile and resolves {count} offline links.")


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
