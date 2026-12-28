import re
s=open('v2/dr4.py').read()
s=s.replace("for i in range(0,len(J),6): run(J[i:i+6])","import os\nbad=lambda f: not os.path.exists(f) or not open(f,encoding='utf8',errors='replace').read(200).startswith(('source_id','solution_id','correlations')) and 'html' in open(f,encoding='utf8',errors='replace').read(300)\nJ=[j for j in J if bad(j[0])]; print('refetch',[j[0] for j in J]); run(J)")
open('v2/dr4.py','w').write(s)
