#!/usr/bin/env python3
import json
import sys
import requests

query = sys.argv[1]
r = requests.get(
    "https://sourcegraph.com/search/stream",
    params={"q": query + " count:100", "v": "V3", "t": "standard", "display": "100"},
    headers={"Accept": "text/event-stream"},
    timeout=120,
)
print("status", r.status_code, "bytes", len(r.content))
r.raise_for_status()
event = None
for line in r.text.splitlines():
    if line.startswith("event: "):
        event = line[7:]
    elif line.startswith("data: ") and event == "matches":
        try:
            items = json.loads(line[6:])
        except json.JSONDecodeError:
            continue
        for item in items:
            if item.get("type") == "content":
                print(f"{item.get('repository')} | {item.get('path')}")
                for lm in item.get("lineMatches") or []:
                    print("   ", lm.get("lineNumber"), lm.get("line", "")[:500])
            else:
                print("TYPE", item.get("type"), str(item)[:500])
