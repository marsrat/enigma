"""Two-implementation replay, not a test of historical authenticity.

Supply a message key AND an independently proposed raw plaintext to
check a claimed solution from first principles. A self-derived round trip
is labelled separately, as is an input with illegible characters.
Never changes an archive character or invents a missing one.
"""
from machine import *
import hashlib,sys
from importlib.metadata import version
FILES={'EHSTQ':'22061941-003-in','RXPSB':'28061941-053-in',
       'KLJBO':'03071941-087-in','LXACA':'05071941-100-in',
       'BYQMZ':'30091941-008-out-grey','FKQLZ':'30091941-011-out-grey',
       'XFEDT':'30091941-012-out-grey'}
def digest(s):return hashlib.sha256(s).hexdigest()
def check(key,w,ring,plug,ref='B',start=None,provided=None):
    m=messages()[key];ct=m['ct'];g,ind=m['ind'].split()
    assert all(k in ABC+'-' for k in ct) and m['n']==len(ct)
    assert w in ORDERS and ref in 'BC' and len(ring)==3
    assert start is None or len(start)==3
    plug=plugs(board(plug))
    if provided is not None:
        if len(provided)!=len(ct) or set(provided)-set(ABC+'-'):
            raise ValueError('Use the exact raw ungrouped plaintext, one symbol per archived slot. Unreadable positions may be hyphens.')
    starts=[impl(w,ring,g,plug,ind,ref) for impl in (crypt,external)]
    assert starts[0]==starts[1]
    use=start or starts[0]
    tests=[impl(w,ring,g,plug,use,ref) for impl in (crypt,external)]
    assert tests[0]==tests[1]
    pts=[impl(w,ring,use,plug,ct,ref) for impl in (crypt,external)]
    assert pts[0]==pts[1]
    hypothesis=provided if provided is not None else pts[0]
    back=[impl(w,ring,use,plug,hypothesis,ref) for impl in (crypt,external)]
    assert back[0]==back[1]
    known=[i for i,v in enumerate(ct) if v!='-']
    diff=[dict(slot=i+1,recorded=ct[i],produced=back[0][i],raw=pts[0][i],proposed=hypothesis[i])
          for i in known if ct[i]!=back[0][i]]
    ok=tests[0]==ind and starts[0]==use
    labelled=provided is not None and start is not None
    complete=len(known)==len(ct)
    equal=complete and back[0].encode('ascii')==ct.encode('ascii')
    category=('fails' if diff or not ok else
              'observed slots only' if not complete else
              'supplied start and plaintext match the entire transcription' if labelled else
              'self-derived reciprocal check only')
    src=ROOT/'sources/spruch'/(FILES.get(key,'')+'.pdf')
    work=dict(label=key,meaning='Five-letter system label excluded from rotor stream',
        historical_status='Not determined by replay. Separate provenance and independence check required.',
        machine='Service Enigma I, slow to fast, windows pre-keypress, standard double step',
        reflector=ref,wheels=' '.join(('','I','II','III','IV','V')[int(k)] for k in w),
        ring_letters=ring,ring_numbers=' '.join(f'{n+1:02}' for n in num(ring)),stecker=plug,
        clear_display=g,encrypted_indicator=ind,derived_start=starts[0],
        tested_start=use,regenerated_indicator=tests[0],indicator_match=ok,
        stored_ciphertext=ct,source_slots=len(ct),legible_letters=len(known),
        unknown_slots=[i+1 for i,v in enumerate(ct) if v=='-'],raw_decryption=pts[0],
        tested_plaintext=hypothesis,regenerated_ciphertext=back[0],disagreements=diff,
        full_body_byte_match=equal,full_supplied_test_passed=bool(labelled and ok and equal),
        validation=category,body_ascii_sha256=digest(ct.encode('ascii')),
        replay_ascii_sha256=digest(back[0].encode('ascii')),implementations=['machine.py','py-enigma '+version('py-enigma')])
    if src.is_file():work.update(facsimile=src.relative_to(ROOT).as_posix(),facsimile_sha256=digest(src.read_bytes()))
    return work
def selftest():
    known='WEGENFXRNVJREQSTOERUNGTABESMELDUNGSOFORTDURQFUNKHQERHER'
    a=('JBIYH','541','EXT','AU BI CY ET FL HK MP NR OX QV')
    z=check(*a,start='TZU',provided=known)
    assert z['full_supplied_test_passed'] and z['indicator_match']
    assert not check(*a,start='TZA',provided=known)['indicator_match']
    assert not check(*a,start='TZU',provided='V'+known[1:])['full_supplied_test_passed']
    assert not check(*a)['full_supplied_test_passed']
    known_bad='WOBLEIBTTAGESMELDUNG'
    bad=check('LXACA','421','YIK','AV BO DK EH IP JW LN MR QS UZ',start='QQS',provided=known_bad)
    assert [v['slot'] for v in bad['disagreements']]==[2,11,16]
    k=check('KLJBO','241','IWE','AC BG DL EI FQ HV JN OY RW TX',start='ZTD')
    assert k['unknown_slots']==[34,41,45,47] and k['indicator_match']
    assert not k['full_body_byte_match'] and not k['disagreements']
    d=ROOT/'results/replay';d.mkdir(exist_ok=True)
    for t,data in [('solved-control',z),('failed-guess',bad),('incomplete-and-unverified',k)]:
        (d/(t+'.json')).write_text(json.dumps(data,indent=2)+'\n')
    print('Independent implementations agree on solved control, wrong start, wrong body, self-derived replay, failed LXACA guess, and incomplete KLJBO example.')
if __name__=='__main__':
    if sys.argv[1:]==['test']:selftest()
    else:
        p=argparse.ArgumentParser(description=__doc__)
        p.add_argument('target');p.add_argument('wheels');p.add_argument('rings');p.add_argument('stecker')
        p.add_argument('--ref',choices=['B','C'],default='B');p.add_argument('--start')
        p.add_argument('--text',help='literal, ungrouped uppercase body before editorial corrections')
        x=p.parse_args()
        result=check(x.target,x.wheels,x.rings,x.stecker,x.ref,x.start,x.text)
        print(json.dumps(result,indent=2))
        if not result['indicator_match'] or result['disagreements']:sys.exit(1)
        if not result['full_supplied_test_passed']:sys.exit(2)
