"""Lists every raw photo from Artemis II's navigation camera in NASA's Planetary Data System: time, file size, address."""
import json, urllib.parse, urllib.request, csv, time
B = 'https://pds.mcp.nasa.gov/api/search/1/products/urn:nasa:pds:artemis2_orion_camera:data_raw_image/members'
Q = '(ref_lid_instrument eq "urn:nasa:pds:context:instrument:artemis2_orion.opnav")'; K = 'ops:Harvest_Info.ops:harvest_date_time'
rows, after = {}, None
while True:
    p = {'limit': 100, 'q': Q, 'sort': K}
    if after: p['search-after'] = after
    r = json.load(urllib.request.urlopen(urllib.request.Request(B + '?' + urllib.parse.urlencode(p), headers={'Accept': 'application/json'}), timeout=60)); D = r['data']; n = len(rows)
    for d in D: q = d['properties']; rows[d['id']] = (d['start_date_time'], q['ops:Data_File_Info.ops:file_size'][0], q['ops:Data_File_Info.ops:file_ref'][0])
    if not D or len(rows) == n: break
    after = D[-1]['properties'][K][0]; time.sleep(.3)
w = csv.writer(open('data/photos.csv', 'w')); w.writerow(['utc', 'bytes', 'url']); w.writerows(sorted(rows.values())); print(len(rows), 'of', r['summary']['hits'])
