"""Independent Fraction proof of a PSD face and every added equation."""
from pathlib import Path
from fractions import Fraction as F
import hashlib
from verify_reduction import exact_model,add


def certificate(path,model):
    tokens=Path(path).read_text().split()
    if tokens[:2]!=['LXZEXPOSE','1']:
        raise ValueError('invalid exposure format')
    count=int(tokens[2]);at=3;terms=[]
    if count<1:
        raise ValueError('empty exposing certificate')
    for _ in range(count):
        k,weight=int(tokens[at]),F(tokens[at+1]);at+=2
        if not 0<=k<len(model['blocks']) or weight<=0:
            raise ValueError('invalid exposing block/weight')
        side,_=model['blocks'][k]
        u=list(map(F,tokens[at:at+side]));at+=side
        if len(u)!=side or not any(u):
            raise ValueError('invalid exposing vector')
        terms.append((k,weight,u))
    if at!=len(tokens):
        raise ValueError('extra/missing exposing data')
    return terms


def verify(original_path,augmented_path,proof_path):
    original,augmented=exact_model(original_path),exact_model(augmented_path)
    for key in ['n','blocks','eq','objective']:
        if original[key]!=augmented[key]:
            raise ValueError('exposure changed original mathematical data')
    if augmented['rows'][:len(original['rows'])]!=original['rows']:
        raise ValueError('exposure changed an existing constraint')
    identity={};expected=[]
    terms=certificate(proof_path,original)
    for k,weight,u in terms:
        side,offset=original['blocks'][k]
        for i in range(side):
            row={}
            for j in range(side):
                if u[j]:
                    add(row,original['rows'][offset+i*side+j],u[j])
            expected.append(row)
            if u[i]:
                add(identity,row,weight*u[i])
    if identity:
        raise ValueError('exposing trace identity is false')
    if augmented['rows'][len(original['rows']):]!=expected:
        raise ValueError('added face equations differ')
    return dict(status='exact_verified',arithmetic='Python fractions.Fraction',
                identity='all affine coefficients exactly zero',psd='positive weighted outer products',
                exposing_vectors=len(terms),added_equalities=len(expected),
                original_sha256=hashlib.sha256(Path(original_path).read_bytes()).hexdigest(),
                augmented_sha256=hashlib.sha256(Path(augmented_path).read_bytes()).hexdigest(),
                certificate_sha256=hashlib.sha256(Path(proof_path).read_bytes()).hexdigest(),
                conclusion='PSD implies F_b*u=0; appended equations preserve the feasible set')
