"""gen_case_study_data.py -- builds the S1 case-study data of riskbench from the Kenneth R. French Data Library files.
Reads the first block (value-weighted returns, percent) of each daily CSV in data-raw/french/, keeps every row dated
2006-01-01 to 2025-12-31, divides by 100 exactly in decimal (0.35 becomes 0.0035) and writes inst/extdata/french_us30_daily.csv.gz and
inst/extdata/french_eu25_daily.csv.gz (gzip with mtime 0, so the bytes are reproducible) and data-raw/PROVENANCE.md.
Assets with a missing code (-99.99, -999) in the sample would be dropped and named (none were).
Run from the repository root: python tools/fixtures/gen_case_study_data.py"""
import csv, gzip, hashlib, io, re, sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
RAW = ROOT / "data-raw" / "french"
SOURCES = {
    "us30": ("30_Industry_Portfolios_Daily.csv", "us30.zip",
             "https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/30_Industry_Portfolios_daily_CSV.zip",
             "30 Industry Portfolios [Daily]"),
    "eu25": ("Europe_25_Portfolios_ME_BE-ME_Daily.csv", "eu25.zip",
             "https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/Europe_25_Portfolios_ME_BE-ME_daily_CSV.zip",
             "25 European Portfolios Formed on Size and Book-to-Market (5 x 5) [Daily]"),
}
MISSING = {"-99.99", "-999", "-999.00"}


def parse_first_block(path):
    lines = path.read_text(encoding="latin-1").splitlines()
    i = 0
    while "Average Value Weighted Returns" not in lines[i]:
        i += 1
    title = lines[i].strip()
    names = [c.strip() for c in lines[i + 1].split(",")][1:]
    i += 2
    dates, rows = [], []
    while i < len(lines) and lines[i].strip():
        parts = [c.strip() for c in lines[i].split(",")]
        assert re.fullmatch(r"\d{8}", parts[0]) and len(parts) == len(names) + 1, lines[i][:60]
        dates.append(parts[0]); rows.append(parts[1:]); i += 1
    return lines[0].strip(), title, names, dates, rows


def main():
    prov = ["# Provenance of the case-study data (S1)", "",
            "Source: Kenneth R. French Data Library, https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html.",
            "Downloaded 26 November 2026 by `curl` from the URLs below; the design (DESIGN.md section 7) was committed",
            "before the download (commit 262adc2). Returns are value-weighted, in percent in the source, divided by 100 here",
            "(an exact decimal shift of the published figures).",
            "International returns are in US dollars, include dividends and capital gains, and are not continuously",
            "compounded (French's description of the developed-market portfolios).", ""]
    for key, (csv_name, zip_name, url, label) in SOURCES.items():
        first, title, names, dates, rows = parse_first_block(RAW / csv_name)
        sel = [k for k, d in enumerate(dates) if "20060101" <= d <= "20251231"]
        drop = sorted({j for k in sel for j, v in enumerate(rows[k]) if v in MISSING})
        keep = [j for j in range(len(names)) if j not in drop]
        buf = io.StringIO(newline="")
        w = csv.writer(buf, lineterminator="\n")
        w.writerow(["date"] + [names[j] for j in keep])
        for k in sel:
            d = dates[k]
            w.writerow([f"{d[:4]}-{d[4:6]}-{d[6:]}"] + [f"{Decimal(rows[k][j]) / 100:f}" for j in keep])
        out = ROOT / "inst" / "extdata" / f"french_{key}_daily.csv.gz"
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "wb") as fh, gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0, compresslevel=9) as gz:
            gz.write(buf.getvalue().encode("utf-8"))
        zsha = hashlib.sha256((RAW / zip_name).read_bytes()).hexdigest()
        csha = hashlib.sha256((RAW / csv_name).read_bytes()).hexdigest()
        prov += [f"## {label}", f"- URL: {url}", f"- zip sha256: {zsha}", f"- csv `{csv_name}` sha256: {csha}",
                 f"- first line: \"{first}\"", f"- block used: \"{title}\" ({len(names)} assets)",
                 f"- rows kept: {len(sel)}, {dates[sel[0]]} to {dates[sel[-1]]} (last date in the file {dates[-1]})",
                 f"- assets dropped for missing codes: {', '.join(names[j] for j in drop) if drop else 'none'}",
                 f"- output: `inst/extdata/{out.name}` sha256 {hashlib.sha256(out.read_bytes()).hexdigest()}", ""]
    prov += ["The script that produced the outputs is tools/fixtures/gen_case_study_data.py; the raw files stay in",
             "data-raw/french/ and are not committed."]
    (ROOT / "data-raw" / "PROVENANCE.md").write_text("\n".join(prov) + "\n")
    print("\n".join(prov))


if __name__ == "__main__":
    main()
