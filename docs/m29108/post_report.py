import json, os, urllib.request, urllib.error

base = os.environ['TENSOR_API_BASE']
user = os.environ['TENSOR_AGENT_USER']
pw = os.environ['TENSOR_AGENT_PASS']

body = json.dumps({'username': user, 'password': pw}).encode()
req = urllib.request.Request(base + '/auth/login', data=body,
                             headers={'Content-Type': 'application/json'})
tok = json.load(urllib.request.urlopen(req))['access_token']

rep = json.load(open('/tmp/report_m29108.json'))
req2 = urllib.request.Request(base + '/tensor/reports',
                              data=json.dumps(rep).encode(),
                              headers={'Content-Type': 'application/json',
                                       'Authorization': 'Bearer ' + tok})
try:
    resp = urllib.request.urlopen(req2)
    out = json.load(resp)
    print('report_id:', out.get('id'), 'status:', resp.status)
except urllib.error.HTTPError as e:
    print('HTTP', e.code, e.read().decode()[:300])
