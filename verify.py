import glob
from rdkit import Chem,RDLogger
from py2opsin import py2opsin
RDLogger.DisableLog('rdApp.*')
rows=sorted({tuple(l.split('\t')) for f in glob.glob('names-*.tsv') for l in open(f).read().split('\n') if l})
res=py2opsin([n for _,n in rows],output_format='SMILES')
ok=none=bad=0;ex=[]
for (s,n),r in zip(rows,res):
    if not r: none+=1; ex.append(('unread',n)); continue
    if Chem.CanonSmiles(s)==Chem.CanonSmiles(r): ok+=1
    else: bad+=1; ex.insert(0,('DIFF',s,n,r))
print(len(rows),'ok',ok,'unread',none,'different',bad,ex[:12])
d=[e for e in ex if e[0]=='DIFF']; print('differences not on a one-carbon parent:',[e for e in d if not e[2].endswith(('methane','methanol'))])
