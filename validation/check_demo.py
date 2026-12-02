"""Check offline browser parity and presentation at desktop and mobile widths.

Run with Playwright and a local installation of Chrome:
    uv run --no-project --with playwright==1.48.0 python validation/check_demo.py
"""

import argparse
import csv
import math
import re
from bisect import bisect_right
from decimal import Decimal, localcontext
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
            records_in_dom = page.locator("[data-field]").evaluate_all(
                """(nodes) => Object.fromEntries(nodes.map(node =>
                    [node.dataset.field, [node.dataset.value, node.textContent]]))"""
            )
            fields = {name: value for name, (value, _) in records_in_dom.items()}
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
            shown = readout_endpoints(message)
            raw = float(row["log_lower"]), float(row["log_upper"])
            assert_outward(shown, raw)
            assert shown == tuple(Decimal(records_in_dom[name][1])
                                  for name in ("log_lower", "log_upper"))
            assert float(fields["log_width"]) == raw[1] - raw[0]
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
    assert chart.evaluate("""(svg) => {
        const a = svg.querySelector('.label-y-title').getBBox();
        const b = svg.querySelector('.label-farebrother').getBBox();
        return a.x + a.width <= b.x;
    }"""), f"Y-axis title overlaps Farebrother at {width}px"
    assert font >= 12, f"Axis font is {font} px at viewport width {width}"
    chart_width = page.locator("figure.wide").evaluate("(figure) => figure.clientWidth")
    expected_width = min(920, width - 40)
    assert chart_width == expected_width, f"Figure width {chart_width}, expected {expected_width}"
    assert not page.locator(".run-details").evaluate("(details) => details.open")
    assert page.locator("nav a[href='#tail-plot']").count() == 1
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


def verify_display_regressions(page, thresholds, assets):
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
    method.select_option("ratio")
    low, high = readout_endpoints(page.locator("#readout").inner_text())
    assert low <= closed_form_log(600) <= high
    if assets:
        page.screenshot(path=assets / "demo_endpoint_600.png")

    method.select_option("joint")
    slider.fill(str(thresholds.index(6000)))
    low_deep, high_deep = readout_endpoints(page.locator("#readout").inner_text())
    assert low_deep < high_deep
    if assets:
        page.screenshot(path=assets / "demo_endpoint_6000.png")

    slider.fill(str(thresholds.index(600)))
    dot = page.locator("#bound-dot")
    target = float(page.locator("#bound-target").get_attribute("x1"))
    full = float(dot.get_attribute("cx"))
    budget.select_option("8")
    limited = float(dot.get_attribute("cx"))
    assert full < target < limited
    assert float(page.locator("#bound-target").get_attribute("x1")) == target
    budget.select_option("5000")
    for rule in ("mass", "ratio", "ratio_tight", "joint"):
        method.select_option(rule)
        assert float(page.locator("#bound-target").get_attribute("x1")) == target, rule
    print(f"Outward q=600 ratio [{low}, {high}] includes the closed form. "
          f"At q=6000 joint endpoints are distinct [{low_deep}, {high_deep}].")
    print(f"q=600 bound mark crosses the fixed target x={target:.2f} "
          f"from {full:.2f} to {limited:.2f} as the cap changes.")


def reference_curve_errors(page, domain):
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
    first, last = domain
    lo, hi = math.log(first), math.log(last)
    probes = [2324, first, last] + [math.exp(lo + (hi - lo) * i / 257) for i in range(1, 257)]
    gaps = []
    for q in probes:
        x = xs[0] + (xs[-1] - xs[0]) * (math.log(q) - lo) / (hi - lo)
        i = min(len(xs) - 2, bisect_right(xs, x) - 1)
        y = ys[i] + (ys[i + 1] - ys[i]) * (x - xs[i]) / (xs[i + 1] - xs[i])
        drawn = f0 + (f1 - f0) * (y - y0) / (y1 - y0)
        gaps.append(abs(drawn - closed_form_log10(q)))
    return gaps[0], max(gaps)


def verify_observations(page, records):
    plotted = [row for row in records if row["method"] == "joint" and row["max_terms"] == "5000"]
    for method, column in (("quadtail", "log_lower"), ("farebrother", "farebrother_log")):
        nodes = page.locator(f'#chart circle[data-series="{method}"]')
        marked_q = nodes.evaluate_all("(marks) => marks.map(mark => Number(mark.dataset.q))")
        expected_q = [float(row["q"]) for row in plotted
                      if row[column] != "NA" and math.isfinite(float(row[column]))]
        assert marked_q == expected_q, f"{method} dots differ from evaluated thresholds"


def inspect_demo(page, docs, assets):
    with (docs / "demo-data.csv").open(newline="") as handle:
        records = list(csv.DictReader(handle))
    thresholds = sorted({float(row["q"]) for row in records})
    domain = min(thresholds), max(thresholds)
    url = (docs / "index.html").as_uri()
    heights = {1600: 1200, 390: 1100, 320: 1100}
    for width, height in heights.items():
        page.set_viewport_size({"width": width, "height": height})
        page.goto(url, wait_until="networkidle")
        spot_error, max_error = reference_curve_errors(page, domain)
        print(f"{width}px reference curve: at q=2324 {spot_error:.8g} log10 units, "
              f"maximum across 259 probes {max_error:.8g}.", flush=True)
        if max_error > MAX_CURVE_ERROR_LOG10 and assets:
            page.screenshot(path=assets / "curve_regression_failure.png")
        assert max_error <= MAX_CURVE_ERROR_LOG10
        verify_observations(page, records)
        font = verify_layout(page, width)
        page.evaluate("window.scrollTo(0, 0)")
        if width == 1600:
            verify_display_regressions(page, thresholds, assets)
        if width == 320 and assets:
            page.screenshot(path=assets / "demo_320.png")
        if width == 1600 and assets:
            page.screenshot(path=assets / "demo.png")
            page.locator("#budget-select").select_option("8")
            assert "missing the" in page.locator("#readout").inner_text()
            assert page.locator("[data-field='status']").get_attribute("data-value") == "term_limit"
            page.screenshot(path=assets / "demo_term_cap.png")
            page.locator("#budget-select").select_option("5000")
            page.locator("#method-select").select_option("ratio_tight")
            assert "included terms" in page.locator("#readout").inner_text()
            assert page.locator("[data-field='status']").get_attribute("data-value") == "converged"
            page.screenshot(path=assets / "demo_ratio.png")
            index = sorted(set(thresholds)).index(1800)
            page.locator("#threshold").fill(str(index))
            page.locator("#chart").screenshot(path=assets / "demo_analytic_curve.png")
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
        print(f"{width}px: {count} exact package records and outward intervals, {font:.2f}px axes, "
              "no title collision or horizontal overflow.")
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
