"""Standalone check of the two KLJBO partial readings. Python 3, no packages.
This file contains the literal proposed output as well as the input so that
the comparisons are falsifiable. A dash consumes one press but supplies no
letter in either direction. Nothing here identifies a unique correct key.
Original form https://www.cryptocellar.org/bgac/spruch/03071941-087-in.pdf
Transcript https://www.cryptocellar.org/bgac/g-army-july-1941.html
"""
from string import ascii_uppercase as ABC
from hashlib import sha256

WIRES = ('EKMFLGDQVZNTOWYHXUSPAIBRCJ',  # I
         'ESOVPZJAYQUIRHXLNFTGKDCMWB',  # IV
         'AJDKSIRUXBLHWTMCQGZNPYFVOE')  # II
REFLECTOR_B = 'YRUHQSLDPXNGOKMIEBFZCWVJAT'
STECKER = 'BZ CH EW GT IY JO LX MQ PU RV'
CLEAR = 'RGN'
INDICATOR = 'KUI'
FORM = 'YNGZO WCIRE SGVEV KFGCN XDTLI KINLB OYL-N TNYBD -NWK- A-UVV'.replace(' ', '')
CASES = (
    ('PJG', 'XVN', 'WOBLE IBTAB ENDMH LDAXG FRVGE ROEMF UEN-S ELOAR -YLH- U-LAE'),
    ('QVF', 'YHM', 'WOBLE IBTAB ENDMH LDVXG FRVGE ROEMF UEN-S ELOAR -YLD- M-EOM'),
)
QUESTION = 'WOBLEIBTABENDMELDUNGFRAGE'
SUB = str.maketrans(STECKER.replace(' ', ''), ''.join(pair[::-1] for pair in STECKER.split()))
def shift(ch, distance):
    return ABC[(ord(ch) - 65 + distance) % 26]
def operate(rings, windows, text):
    """Three-wheel Service Enigma. Step before each press, even a gap."""
    output = []
    left, middle, right = windows
    for ch in text:
        slow = middle == 'J'  # notch IV
        advance = slow or right == 'E'  # notch II
        left = shift(left, int(slow))
        middle = shift(middle, int(advance))
        right = shift(right, 1)
        if ch == '-':
            output.append('-')
            continue
        assert ch in ABC
        offsets = [ord(a) - ord(b) for a,b in zip((left, middle, right), rings)]
        signal = ch.translate(SUB)
        for j in (2, 1, 0):
            inside = shift(signal, offsets[j])
            signal = shift(WIRES[j][ABC.index(inside)], -offsets[j])
        signal = REFLECTOR_B[ABC.index(signal)]
        for j in (0, 1, 2):
            inside = shift(signal, offsets[j])
            signal = shift(ABC[WIRES[j].index(inside)], -offsets[j])
        output.append(signal.translate(SUB))
    return ''.join(output)
def main():
    if not __debug__:
        raise RuntimeError('Run without -O to check assertions.')
    assert len(FORM) == 50 and [i+1 for i,c in enumerate(FORM) if c=='-'] == [34,41,45,47]
    for rings, expected_key, expected_output in CASES:
        key = operate(rings, CLEAR, INDICATOR)
        assert key == expected_key and operate(rings, CLEAR, key) == INDICATOR
        reading = expected_output.replace(' ', '')
        assert operate(rings, key, FORM) == reading
        reproduced = operate(rings, key, reading)
        assert reproduced.encode('ascii') == FORM.encode('ascii')
        trial = operate(rings, key, QUESTION)
        delta = [(j+1, c, x) for j,(c,x) in enumerate(zip(FORM,trial)) if c != x]
        assert [d[0] for d in delta] == [15,18,19,23]
        print('B / I IV II /', rings, '/', STECKER, '/', CLEAR, INDICATOR, '/', key)
        print('Literal output       ', expected_output)
        print('Observed grid        ', reproduced)
        print('Grid SHA-256         ', sha256(reproduced.encode('ascii')).hexdigest())
        print('If question corrected', delta, '(slot, recorded, produced)')
    print('Both trials match the indicator and all 46 legible positions.')
    print('Four positions are unknown. The proposed question fails four observed positions.')
    print('No complete verified solution.')
if __name__ == '__main__':
    main()
