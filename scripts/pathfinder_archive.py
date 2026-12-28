# SPDX-License-Identifier: GPL-3.0-only
"""Discover exact LPF archive product metadata for the published study.

No telemetry is published or redistributed by this script.
"""
import argparse
from datetime import date
import json
from urllib.parse import urlencode
from urllib.request import urlopen


BASE = "https://lpf.esac.esa.int/lpfsa/aio/"
MAGNETIC = ("LDT10286","LDT10287","LDT10288","LDT10276","LDT10277","LDT10278",
            "LDT10279","LDT10280","LDT10281","LDT10283","LDT10284","LDT10285")
THRUSTERS = tuple(f"GST100{i}" for i in range(94,100))


def metadata(day, name=None):
    """Date query verified against ESA's live AIO metadata interface."""
    args = {"RESOURCE_CLASS":"ANALYSIS_OBJECT",
            "SELECTED_FIELDS":"DISTINCT ANALYSIS_OBJECT_DOY.DOY,ANALYSIS_OBJECT.NAME,ANALYSIS_OBJECT.LEVEL,ANALYSIS_OBJECT.ORIGIN,ANALYSIS_OBJECT.FILESIZE",
            "ANALYSIS_OBJECT_DOY.DOY":f"{day} 00:00:00",
            "PAGE_SIZE":100,"RETURN_TYPE":"JSON"}
    if name:
        args["ANALYSIS_OBJECT.NAME"] = name
    with urlopen(BASE+"metadata-action?"+urlencode(args),timeout=120) as response:
        payload=json.load(response)
    if payload.get("resourceClass") != "ANALYSIS_OBJECT" or not isinstance(payload.get("data"),list):
        raise ValueError("unexpected archive metadata response")
    return payload["data"]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date",type=date.fromisoformat,default=date(2017,2,14))
    args=parser.parse_args()
    if not date(2017,2,13)<=args.date<=date(2017,3,1):
        parser.error("date is outside the published stationary study")
    names=("Delta-g-x-L0-66","Delta-g-x-L3-66",*MAGNETIC,*THRUSTERS)
    rows=metadata(args.date)
    selected=[r for r in rows if r.get("ANALYSIS_OBJECT__NAME") in names]
    for name in names:
        if not any(r.get("ANALYSIS_OBJECT__NAME")==name for r in selected):
            selected.extend(metadata(args.date,name))
    print(json.dumps({"date":str(args.date),"archive":BASE,"products":selected,
                      "missing":[n for n in names if not any(r.get("ANALYSIS_OBJECT__NAME")==n for r in selected)],
                      "physics_qualified":False},indent=2))


if __name__=="__main__":
    main()
