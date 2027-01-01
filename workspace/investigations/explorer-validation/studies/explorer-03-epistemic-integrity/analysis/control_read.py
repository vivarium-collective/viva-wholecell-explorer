from newnums import d, new
ctl={**d('control_columns'),**d('control_clean')}; cl={**d('columns'),**d('unreplayed')}
base={'X1':'C7','X2':'C6','X3':'G2','X4':'G3','X5':'G5','X6':'C7','X7':'C2','X8':'C4','X9':'G2','X10':'G4'}
say={'X1':'Not recorded in this run','X2':'Transcription of this unit not recorded','X3':'Replay required','X4':'Replay required','X5':'did not store changes by process'}
for k in sorted(ctl,key=lambda x:int(x[1:])): print(k,ctl[k].get('did'),('NOT FOUND' if say[k] in ctl[k]['text'] else 'message gone: found') if k in say else ('value '+str(new(cl[base[k]],ctl[k])[-1:])))
for c,a in (('columns','clean_columns'),('novalue','clean_novalue'),('ids','clean_ids'),('unsourced','clean_unsourced'),('units','clean_units')):
    for k in d(c):
        x=new(d(a)[k],d(c)[k]) if k in d(a) else []
        if x: print(c,k,len(x),x[:7])
t=d('unsourced2')['P6']['text']; print('P6',[x for x in t.split('\n') if 'files from' in x or 'adjustments' in x]); print('G6',[x for x in d('unreplayed2')['G6']['text'].split('\n') if 'bundance' in x or 'ecord' in x or 'eplay' in x]); print('C10',[x for x in d('columns')['C10']['text'].split('\n') if 'KeyError' in x]); i=d('ids')['I1']['text'].find('0 → 0'); print('I1',d('ids')['I1']['text'][i-300:i+40])
