"""Static exact-pin contract scripts/fleet_metrics.py (#709)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "scripts" / "fleet_metrics.py"
EXPECTED_SIZE = 1116
EXPECTED_SHA256 = "314f89594e5afc5b8bff8ee3a4605305801a1fb4086afdd543a8057e03e4d827"
HEADINGS = ['#!/usr/bin/env python3', '"""Print queue metrics from GitHub labels. Usage: GITHUB_TOKEN=... metrics.py owner/repo"""', 'import json, os, sys, urllib.request, collections', "repo=sys.argv[1]; tok=os.environ.get('GITHUB_TOKEN','')", 'def get(path):', " req=urllib.request.Request('https://api.github.com'+path,headers={'Accept':'application/vnd.github+json',**({'Authorization':'Bearer '+tok} if tok else {})})", ' return json.load(urllib.request.urlopen(req))', "issues=get(f'/repos/{repo}/issues?state=all&per_page=100')", "c=collections.Counter(l['name'] for i in issues for l in i['labels'])", "core=sum(1 for i in issues if i['state']=='closed' and not any(l['name']=='fallback' for l in i['labels']))", "fb=sum(1 for i in issues if i['state']=='closed' and any(l['name']=='fallback' for l in i['labels']))", "print(json.dumps({'queue_depth':c['status:ready'],'in_progress':c['status:in-progress'],'review':c['status:review'],'blocked':c['status:blocked'],'queue_starved':c['queue:starved'],'physics_verified_merges':c['physics-gate:passed'],'core_closed':core,'fallback_closed':fb,'core_to_fallback_ratio':(core/fb if fb else None)},indent=2))"]
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
