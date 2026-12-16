import json,re,collections
R='/home/claude/results/'
d=json.load(open(R+'missense_scored_groups.json'))
D=json.load(open('/tmp/D_var.json'))
G={'Pathogenic / likely pathogenic':'P','Uncertain significance (VUS)':'U','Conflicting':'C','Benign / likely benign':'B','Other':'O'}
V={g:{} for g in D}
for x in d:
    V[x['gene']].setdefault(str(x['pos']),[]).append([x['ref']+str(x['pos'])+x['alt'] if False else x['protein_change'].replace('p.',''),G[x['group']],round(x['p_lof_like'],3),x['tier'][:1] if x['tier'][:1] in 'ABC' else ('P' if x['tier'].startswith('Control: p') else ('N' if x['tier'].startswith('Control: n') else ''))])
cnt={g:collections.Counter(G[x['group']] for x in d if x['gene']==g) for g in D}
print(cnt, {g:len(v) for g,v in V.items()})
json.dump({'D':D,'V':V,'cnt':cnt},open('data.json','w'),ensure_ascii=False)
