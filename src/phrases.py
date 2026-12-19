"""Whole-message hypotheses for LXACA. Dots mean omitted constraints.
Never emend a ciphertext. Report the raw decrypt and the unsatisfied slots."""
from bombe import *
import itertools as it
def lx():
    phrases=set()
    for k,d in json.loads((ROOT/'data/controls.json').read_text()).items():
        if len(d['pt'])==20:phrases.add(d['pt'])
    reports='TAGESMELDUNG ZAHLENMELDUNG VERLUSTMELDUNG MELDUNG MELDUNGEN TAGESMELDG ZAHLENMELDG ZAHLENMELD TAGESMELD VERSORGUNGSMELDUNG ABENDMELDUNG MORGENMELDUNG FUNKSPRUQ FUNKMELDUNG MELDG VERBINDUNG VERMISSTENMELDUNG DIVARZT DIVISION ROEMEINSBERTA ROEMXEINSXBERTA EINSBERTA EINSXBERTA QUELLE QUARTIERMEISTER QUARTIER QUELLEXABT QUARTXABT VORTRUPP NACHSCHUB NAQSQUB NAQSQUBFUEHRER KOLONNE KOLONNEN FUNKSTELLE BETRIEBSSTOFF BETRIEBSTOFF KRAFTSTOFF MUNITION TRANSPORT DIVGEFXSTAND DIVGEFSTAND DIVXGEFXSTAND GEFEQTSSTAND GEFSTAND STANDORT VERSORGUNG FUNKANTWORT ANTWORT FUNKWAGEN VERPFLEGUNG VERPFL HAUPTVERBANDPLATZ HVPL HVP SANXKOMP FELDLAZARETT VERLUSTE NACHRICHT NAQRIQT NACHRICHTEN UNTERLAGEN SPRUQ VERMISSTE UNTERKUNFT'.split()
    for x in reports:
        for lead in ['WOBLEIBT','WOBLEIBEN','WOBLEIBTDIE','WOBLEIBTDER','WOBLEIBTDAS','WOIST','WOLIEGT','WOBEFINDETSIQ','WOBEFINDETSICH','WOSTEHT','WOSIND','WANNKOMMT','WANNTRIFFTEIN','WIEIST','WIEVIEL','WO','BITTEUM','ERBITTE','ERBITTESOFORT','ERBITTEDRINGEND','ERWARTE','SOFORT','AN','KEINE','FEHLT','BISHERKEINE','BISHERKEIN','NOQKEINE','NOQKEIN','KEIN','HIER','ANFORDERUNG','']:
            for end in ['', 'FRAGE','FRAGEX','FRAGEZEIQEN','SOFORT','SOFORTMELDEN','MELDEN','MELDENX','UMGEHEND','DRINGEND','FEHLT','NOQNIQTHIER','FEHLTNOQ','NOQAUS','SOFORTFUN KEN'.replace(' ',''),'ERBETEN','BESTAETIGEN','EINGEGANGEN','DURQFUNK','DURQGEBEN','HER','ABGEBEN','HIERHER','X']:
                s=lead+x+end
                if len(s)==20:phrases.add(s)
                if len(s)==19 and lead in ['WOBLEIBT','WOIST','WOLIEGT','AN','WOSTEHT','ERBITTE','BITTEUM']:
                    phrases.add(lead+'X'+x+end);phrases.add(s+'X')
    for st in ['JAWOHL','VERSTANDEN','SPRUQVERSTANDEN','ERHALTEN','HIER','STANDORT','SPRUQERHALTEN','EMPFA NGEN'.replace(' ',''),'ESBLEIBTDABEI','EINVERSTANDEN','FUNKVERBINDUNG','VERBINDUNGMIT','QUARTIER','KEINEBESONDEREN','ROEMEINSBERTA','SSDIVISION','SSXDIVX','SSXTOTENKOPFX','DIVISION','EINSBERTA','EINSXBERTA']:
        for end in ['DANKE','XENDE','BESTAETIGT','EINGEGANGEN','QUELLE','ROEMEINSBERTA','ROEMXEINSXBERTA','GEZ','BESTAETIGE','EMPFAENGT','VERSTANDEN','SOFORTMELDEN','HIER','INORDNUNG','VERBINDUNG','SOFORT','EINVERSTANDEN','VORKOMMNISSE','EREIGNISSE','MELDUNGEN','FRAGE']:
            for sep in ['','X']:
                if len(st+sep+end)==20:phrases.add(st+sep+end)
    phrases.update(['WOBLEIBTTAGESMELDUNG','WOBLEIBTMELDUNGFRAGE','WOBLEIBTDIVARZTFRAGE','WOBLEIBTDERDIVARZTXX','WOISTROEMEINSBERTAXX'])
    def rank(s):
        return (0 if s=='WOBLEIBTTAGESMELDUNG' else 1 if s.startswith('WOBLEIBT') else 2 if s.startswith(('WOIST','WOSTEHT','ERBITTE','BITTEUM')) else 3,s)
    return sorted(phrases,key=rank)
def masks(ct,phrases,errors):
    seen=set()
    for pt in phrases:
        assert len(pt)==len(ct),pt
        same=[i for i in range(len(pt)) if pt[i]==ct[i]]
        if len(same)>errors:continue
        for omit in it.combinations([i for i in range(len(pt)) if i not in same],errors-len(same)):
            x=''.join('.' if i in same or i in omit else c for i,c in enumerate(pt))
            if x not in seen:yield x;seen.add(x)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag');p.add_argument('--errors',type=int,default=0)
    p.add_argument('--top',type=int);p.add_argument('--start',type=int,default=0);p.add_argument('--ref',default='B')
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    p.add_argument('--custom')
    a=p.parse_args()
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    ct=messages()['LXACA']['ct'];pts=a.custom.split(',') if a.custom else lx()
    xs=list(masks(ct,pts[:a.top],a.errors))
    (d/'tested.txt').write_text('\n'.join(xs))
    print('Eligible masks',len(xs),'phrases',len(pts),a)
    start=a.start
    if (d/'next').exists():start=max(start,int((d/'next').read_text()))
    for i,crib in enumerate(xs[start:],start):
        if time.time()>dt.datetime.fromisoformat(a.until).timestamp() or (d/'STOP').exists():break
        scan('LXACA',crib,0,a.ref,workers=a.threads)
        (d/'next').write_text(str(i+1))

