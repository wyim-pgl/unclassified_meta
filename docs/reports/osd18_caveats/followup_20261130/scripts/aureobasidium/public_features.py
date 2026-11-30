import csv, gzip, sys
from Bio import SeqIO
with gzip.open(sys.argv[1], 'rt') as src, open(sys.argv[2],'w') as out:
    writer = csv.writer(out, delimiter='\t',lineterminator='\n')
    writer.writerow(['accession','feature','start','end'])
    for rec in SeqIO.parse(src, 'genbank'):
        if rec.annotations.get('organism','').split(' ')[0]!='Aureobasidium': continue
        for f in rec.features:
            product=' '.join(f.qualifiers.get('product',[])).lower()
            if 'internal transcribed spacer' in product:
                writer.writerow([rec.id,product,int(f.location.start),int(f.location.end)])
