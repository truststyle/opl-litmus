#!/usr/bin/env python3
# pharma_litmus.py — "Magic Paddle" front-stage checks, pharmaceutical supply chain edition.
# Data: SCMS Delivery History (USAID/PEPFAR global health commodity shipments, 10,324
# public records, 2006-2015; the standard open pharma-supply-chain dataset mirrored on
# Kaggle/GitHub; source: US Agency for International Development, Supply Chain
# Management System). Event-level transaction data: NO network topology.
#
# SCOPE NOTE (the point of this edition): "supply chain" data is order/shipment/price
# records, not a network. So the gates re-derive per scope:
#   G1 data integrity   : dates parse; field completeness (numeric or declared-flag).
#   G2 time sanity      : delivered vs scheduled date ordering; implausible extremes.
#   G3 conservation     : cross-field reconciliation  Line Item Value == Pack Price x
#                         Quantity  (exact decimal arithmetic; tolerance 1 cent).
#   G4 delay screening  : delivery-delay distribution + ranking by shipment mode /
#                         vendor (the "deadline-margin" analogue; ranking, not a gate).
#   N-1 / connectivity / capacity-utilization: OUT OF SCOPE, DECLARED. There is no
#     graph here. Applying network gates to transaction records would be category
#     error; the heavy computation these gates precede is demand forecasting /
#     replenishment optimization on clean inputs.
# Verdicts: PASS / ALERT / FAIL with defect class. Screening demo on public data;
# no operational claims.
import csv, datetime, collections, statistics
from decimal import Decimal as D

rows = list(csv.DictReader(open("SCMS_Delivery_History_Dataset.csv", encoding="utf-8-sig")))
report, fails = [], []
def add(cls, msg, bad=False):
    report.append(f"  [{cls}] {msg}")
    if bad: fails.append(cls)

def trydate(s):
    for f in ("%d-%b-%y", "%Y-%m-%d", "%m/%d/%y", "%d/%m/%Y"):
        try: return datetime.datetime.strptime(s.strip(), f).date()
        except: pass
    return None

# G1 data integrity
n = len(rows)
bad_dates = sum(1 for r in rows if not trydate(r["Scheduled Delivery Date"]) or not trydate(r["Delivered to Client Date"]))
add("data", f"{n} shipment records; unparseable dates: {bad_dates}", bad_dates > 0)
freight_bad = sum(1 for r in rows if not r["Freight Cost (USD)"].replace(".","",1).replace(",","").replace(" ","").lstrip("-").isdigit())
weight_bad = sum(1 for r in rows if not r["Weight (Kilograms)"].replace(".","",1).replace(",","").replace(" ","").lstrip("-").isdigit())
add("data", f"non-numeric freight cost: {freight_bad} ({100*freight_bad/n:.0f}%), "
            f"non-numeric weight: {weight_bad} ({100*weight_bad/n:.0f}%) — utilization "
            f"screening impossible on those rows; flagged, not faked")

# G3 conservation: Line Item Value == Pack Price x Quantity (exact decimals)
mism, worst = 0, []
for r in rows:
    try:
        q = D(r["Line Item Quantity"]); p = D(r["Pack Price"]); v = D(r["Line Item Value"])
        d = abs(q * p - v)
        if d > D("0.01"):
            mism += 1; worst.append((d, r["ID"]))
    except Exception:
        pass
worst.sort(reverse=True)
sub = sum(1 for d, _ in worst if d < 1)
add("conservation", f"amount reconciliation (value == pack price x qty): {mism}/{n} "
            f"mismatches ({100*mism/n:.1f}%); {sub} of them sub-dollar (rounding-like), "
            f"{mism - sub} substantive; worst |gap| ${float(worst[0][0]):.2f} (record {worst[0][1]})",
    mism - sub > 0)

# G2 time sanity + G4 delay screening
delays = []
for r in rows:
    sd, dd = trydate(r["Scheduled Delivery Date"]), trydate(r["Delivered to Client Date"])
    if sd and dd: delays.append(((dd - sd).days, r["Shipment Mode"], r["Vendor"], r["Country"]))
absurd = [d for d, *_, in delays if d < -200]
add("data", f"implausible early deliveries (>200 days before schedule): {len(absurd)} "
            f"(min {min(absurd) if absurd else 0} days) — scheduled-date entry errors",
    len(absurd) > 0)
late30 = sum(1 for d, *_ in delays if d > 30)
late90 = sum(1 for d, *_ in delays if d > 90)
add("time", f"delay profile: median {statistics.median(d for d,*_ in delays):.0f} days, "
            f"mean {statistics.mean(d for d,*_ in delays):+.1f}; late >30d: {late30} "
            f"({100*late30/len(delays):.1f}%), >90d: {late90}; max {max(d for d,*_ in delays)} days")
bymode = collections.defaultdict(list)
for d, m, *_ in delays: bymode[m].append(d)
rank = sorted(((m, sum(1 for x in ds if x > 30) / len(ds), len(ds)) for m, ds in bymode.items()),
              key=lambda t: -t[1])
add("time", "late-30d ranking by mode: " + ", ".join(f"{m} {100*p:.1f}% (n={n_})" for m, p, n_ in rank))
add("scope", "N-1 / connectivity / utilization gates: OUT OF SCOPE, DECLARED — this is "
            "transaction-level supply chain data (orders, prices, lead times), not a "
            "network topology. The heavy computation these gates precede is demand "
            "forecasting / replenishment optimization on clean inputs.")

verdict = ("FAIL: " + fails[0]) if fails else "PASS (with findings)"
print("== SCMS pharma supply chain front-stage checks (10,324 records, USAID/PEPFAR 2006-2015)")
print("\n".join(report))
print(f"  VERDICT: {verdict}")
