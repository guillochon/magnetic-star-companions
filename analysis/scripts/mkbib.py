import re,sys
t=open('refs1.bib',encoding='utf8').read()+'\n'+open('refs2.bib',encoding='utf8').read(); K={'2022MNRAS.510.5821K':'Kochukhov2022','2015A&A...581A.138B':'Bernhard2015','2016AJ....152..104H':'Hummerich2016','2023A&A...676A..55L':'LabadieBartz2023','2015JATIS...1a4003R':'Ricker2015','2014MNRAS.441.2515M':'Murphy2014','2012MNRAS.422..738S':'Shibahashi2012','2014psce.conf..270M':'Mikulasek2014','2017MNRAS.464..933K':'Krticka2017','2025A&A...696A.129T':'Takahashi2025','2002A&A...394..151C':'Carrier2002','2023A&A...674A...9H':'Halbwachs2023','2019Natur.574..211S':'Schneider2019','2026arXiv261204623A':'Arenou2026','2026arXiv261232025R':'Islam2026','2026arXiv261206191G':'GaiaDR42026','2022ApJ...935..167A':'Astropy2022','1998A&A...339..822P':'Pyper1998','1950MNRAS.110..395S':'Stibbs1950','2020MNRAS.493.3293B':'Bernhard2020','2020RNAAS...4..201C':'Caldwell2020','2020RNAAS...4..204H':'Huang2020','2026arXiv261204042B':'Blomme2026','2016SPIE.9913E..3EJ':'Jenkins2016'}
out=[]
for e in re.split(r'\n(?=@)',t):
    m=re.match(r'\s*@(\w+)\{([^,]+),',e)
    if not m or m[2] not in K: continue
    e=e.strip(); e=e.replace(m[2],K[m[2]],1); a=re.search(r'author = \{(.*?)\},\n',e,re.S); L=a[1].split(' and '); 
    if len(L)>8: e=e.replace(a[1],' and '.join(L[:3])+' and others')
    e=re.sub(r'\n\s*(keywords|adsnote|abstract)\s*=\s*\{.*?\},?(?=\n)','',e,flags=re.S); e=re.sub(r',?\s*\}\s*$','\n}',e); out.append(e)
print(len(out),'of',len(K)); open(sys.argv[1],'w',encoding='utf8').write('\n\n'.join(out)+'\n')
