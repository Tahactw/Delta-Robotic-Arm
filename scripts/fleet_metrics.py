#!/usr/bin/env python3
"""Print queue metrics from GitHub labels. Usage: GITHUB_TOKEN=... metrics.py owner/repo"""
import json, os, sys, urllib.request, collections
repo=sys.argv[1]; tok=os.environ.get('GITHUB_TOKEN','')
def get(path):
 req=urllib.request.Request('https://api.github.com'+path,headers={'Accept':'application/vnd.github+json',**({'Authorization':'Bearer '+tok} if tok else {})})
 return json.load(urllib.request.urlopen(req))
issues=get(f'/repos/{repo}/issues?state=all&per_page=100')
c=collections.Counter(l['name'] for i in issues for l in i['labels'])
core=sum(1 for i in issues if i['state']=='closed' and not any(l['name']=='fallback' for l in i['labels']))
fb=sum(1 for i in issues if i['state']=='closed' and any(l['name']=='fallback' for l in i['labels']))
print(json.dumps({'queue_depth':c['status:ready'],'in_progress':c['status:in-progress'],'review':c['status:review'],'blocked':c['status:blocked'],'queue_starved':c['queue:starved'],'physics_verified_merges':c['physics-gate:passed'],'core_closed':core,'fallback_closed':fb,'core_to_fallback_ratio':(core/fb if fb else None)},indent=2))
