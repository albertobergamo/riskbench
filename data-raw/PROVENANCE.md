# Provenance of the case-study data (S1)

Source: Kenneth R. French Data Library, https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html.
Downloaded 26 November 2026 by `curl` from the URLs below; the design (DESIGN.md section 7) was committed
before the download (commit 262adc2). Returns are value-weighted, in percent in the source, divided by 100 here
(an exact decimal shift of the published figures).
International returns are in US dollars, include dividends and capital gains, and are not continuously
compounded (French's description of the developed-market portfolios).

## 30 Industry Portfolios [Daily]
- URL: https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/30_Industry_Portfolios_daily_CSV.zip
- zip sha256: e9278f00793c8b6d59f2ef6fd813af97d02ec601bfe8a835b111c6b65c1b24c6
- csv `30_Industry_Portfolios_Daily.csv` sha256: 7459e31e208d74a6a8517b363b550b5e4be8be7c83a9db2b33a57949a9e42157
- first line: "This file was created by CMPT_IND_RETS using the 202609 CRSP database."
- block used: "Average Value Weighted Returns -- Daily" (30 assets)
- rows kept: 5031, 20060103 to 20251231 (last date in the file 20260930)
- assets dropped for missing codes: none
- output: `inst/extdata/french_us30_daily.csv.gz` sha256 1af9207d8bcf646e14363a5198525126fdd25708a2c4155492930d4b58abf0ac

## 25 European Portfolios Formed on Size and Book-to-Market (5 x 5) [Daily]
- URL: https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/Europe_25_Portfolios_ME_BE-ME_daily_CSV.zip
- zip sha256: 5c108d1b0a9ffe9fca49e25db7ca8cb89a39e8c537d5e0526e7c67e657cd05b5
- csv `Europe_25_Portfolios_ME_BE-ME_Daily.csv` sha256: c50787a738777922392cf4aaa2520e88605259b7f9d1408be1a6d8c8e925a959
- first line: "This file was created using the 202609 Bloomberg database. It contains"
- block used: "Average Value Weighted Returns -- Daily" (25 assets)
- rows kept: 5218, 20060102 to 20251231 (last date in the file 20260930)
- assets dropped for missing codes: none
- output: `inst/extdata/french_eu25_daily.csv.gz` sha256 31e5f5ee3307f9f37a9019c685dc8b06c21e09c8b8e6f94acb1b8458ff276886

The script that produced the outputs is tools/fixtures/gen_case_study_data.py; the raw files stay in
data-raw/french/ and are not committed.
