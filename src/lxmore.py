"""LXACA follow-up questions, mostly short wording or messages asking for a repeat.
A missing letter in a long form here is omitted before any key press, not
removed from the recorded transmission. The result is an experimental
dictionary, not a claim about actual historical wording.
"""
from paths import *
from collections import Counter
def get():
    ct=messages()['LXACA']['ct'];old=set()
    for tag in ['lx4','lx5','lx6','lx8','lx10']:
        cfg=json.loads((ROOT/'results'/tag/'plan.json').read_text())
        old.update(cfg.get('targets',[]))
        if 'hyp' in cfg:old.add(cfg['hyp'])
    final={};kind={}
    def add(s,typ,extra=0):
        if len(s)+extra!=len(ct):return
        s=s+'X'*extra
        assert set(s)<=set(ABC)
        if s in old or s in final:return
        final[s]=sum(c==b for c,b in zip(ct,s));kind[s]=typ
    def pad(s,typ,limit=1):
        for i in range(limit+1):add(s,typ,i)
    for base in ['WOBLEIBTROEMEINSBERTA','WOBLEIBTZAHLENMELDUNG']:
        for j in range(len(base)):add(base[:j]+base[j+1:],'one omission')
    for word in ['ANTWORT','NAQRIQT','MELDUNG','MELDGN','MELDGEN','ZAHLEN','BERIQT','FUNKSQ','FUNKER','BETRSTOFF','VERPFLEGUNG','VERBINDUNG','VERSORGUNG','VERSORGMELDG','ZAHLENMELDG','MELDEKOPF','TAGESMELDG','TAGESBERIQT','TAGESMELD','TAGESMLDG','ABENDMELDG','ABENDMELDUNG','NAQMELDUNG','NAQMELDUNGEN','MUNMELDUNG','MUNXMELDUNG','MUNITION','ZAHLENMLDG','EINSBERTA','EINSXBERTA','ROEMIB','ROEMEINSBERTA','ROEMXEINSBERTA','ROEMEINSXBERTA','QUELLEXABT','QUARTXABT','GEFEQTSSTAND','STANDORT','GEFXSTAND','DIVXGEFXSTAND','BESQEID','BESTAETIGUNG','MUNXEMPFAENGE','DIVARZT','KOLONNE','PANZER','FUEHRER','BEFEHL','NACHSCHUB','NAQSQUB','KRAFTSTOFF','BETRIEBSSTOFF','AUSKUNFT','RUECKMELDUNG','RUECKANTWORT','RUEKMELDUNG','MELDEFAHRER','KURIER','QUARTIERMSTR','NACHTMELDUNG','NAQTMELDUNG','WIEDERHOLUNG']:
        for prefix in ['WOBLEIBT','WOBLEIBTX','WOXBLEIBT','WOIST','WOISTX','WANNKOMMT','WO','WOX','WOBLEIBTDIE','WOBLEIBTDER']:
            for tail in ['', 'FRAGE','XFRAGE']:
                s=prefix+word+tail
                if prefix in ['WO','WOX'] and not tail:continue
                pad(s,'question',1)
    for text in ['TAGESMELDUNG','ZAHLENMELDUNG','NAQMELDUNG','ABENDMELDUNG','ZAHLENMELDG','MELDUNG','MELDUNGEN','STANDORT','GEFEQTSSTAND','MARSQWEG','MUNXMELDUNG','VERPFLEGUNG','KRAFTSTOFF','BETRIEBSSTOFF','VERBRAUQ','MUNITION']:
        for pre in ['BITTEUM','ERBITTE','DRINGEND','SOFORT','SOFORTX','UMGEHEND','KEINE','BISHERKEINE','WIEDERHOLE','ANFORDERUNG','MELDET','MELDEN','BITTESOFORT','ERBITTESOFORT','ERWARTE']:
            pad(pre+text,'request')
        for tail in ['FUNKEN','DURQFUNK','NACHHOLEN','NAQHOLEN','NOQOFFEN','FEHLT','FEHLTNOQ','NOQNIQTDA','SOFORT','SOFORTMELDEN','MELDEN','HERGEBEN','ERBETEN','ERFORDERLIQ','NACHREIQEN','NAQREIQEN','ANFORDERN','UEBERMITTELN','WIEDERHOLEN','UEBERFAELLIG','FUERDENVIER','FUERVIER','FUERVIERXSIEBEN','FUERGESTERN','VONVIER','VONHEUTE','BISJETZT']:
            pad(text+tail,'request')
    for first in ['BITTE','ERBITTE','BITTEUM','ERBITTESOFORT','SOFORT','FUNKSPRUQ','SPRUQ','SPRUQX','LETZTENSPRUQ','FUNKMELDUNG','FUNKSQ','MELDUNG','FUNKSCHREIBEN','ANTWORT','WIEDERHOLE','WIEDERHOLEN','SPRUQNIQT','NIQT','NOQNIQT','BISHERNIQT','BISHERKEIN','NIQTVERSTANDEN','BITTEWIEDERHOLEN','VERBINDUNG','SPRUQUNLESBAR','FUNKSQNIQT','FUNKSQRIFT','DRINGEND']:
        for end in ['WIEDERHOLUNG','WIEDERHOLEN','ANTWORT','ANTWORTEN','BESTAETIGUNG','BESTAETIGEN','WIEDERHOLENX','WIEDERHOLT','VERSTANDEN','ERHALTEN','AUFGENOMMEN','NIQTERHALTEN','WIEDERHOLE','UNVERSTAENDLIQ','VERBINDUNG','FUNKMELDUNG','FUNKANTWORT','SOFORTMELDEN','MELDUNG','EINGEGANGEN']:
            if first.startswith(('NIQT','NOQNIQT','BISHER')) and end not in ['VERSTANDEN','ERHALTEN','AUFGENOMMEN','EINGEGANGEN']:continue
            if first.startswith('WIEDERHOL') and end.startswith('WIEDERHOL'):continue
            pad(first+end,'communications')
    for site in ['LUDSEN','LUDZEN','LUZA','LUDZA','ROSITTEN','ROSITEN','KARSAVA','KARSAU','KARSOWKA','DUENABURG','RESCHIZA','RESHIZA','WARKLAN','OSTROW','OPOTSCHKA','REZEKNE']:
        for pre in ['STANDORT','STANDORTX','QUARTXABTX','QUELLEXABTX','GEFXSTANDX','GEFEQTSSTANDX','KORPSGEFXSTX','KORPSGEFXSTANDX','ABHOLENINX','AMX','INX','X','']:
            for loc in [site,site+'X'+site,site*2]:pad(pre+loc,'place')
    return final,kind
if __name__=='__main__':
    forms,kind=get();print(Counter(kind.values()),Counter(forms.values()))
    for letter,bounds in [('more-a',('one omission','question')),('more-b',('place','communications','request')),
                          ('short',('question','request','communications','place')),('omit',('one omission',))]:
        dest=ROOT/'data'/f'lx-{letter}.txt';a=[s for s,n in forms.items() if kind[s] in bounds and n<=(1 if letter=='short' else 2)]
        print(dest.name,len(a),Counter(forms[s] for s in a))
        text='\n'.join(a)+'\n'
        if dest.exists():assert text==dest.read_text()
        else:dest.write_text(text)

