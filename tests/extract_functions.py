"""Copy the functions of the app into one Octave script, so they run without the interface.

Usage: python extract_functions.py ../LAMP_M3E.m app_functions.m
"""
import re,sys
src,dst=sys.argv[1:3]
L=open(src,encoding='utf-8').read().split('\n')
G='global P D domainNames fig mu0 Hloop_Apm mixData0 mineralNames mixData0Mag'
out=['1;'];i=1;names=[]
while i<len(L):
    m=re.match(r'^( {4})?function\s+(?:[^=]*=\s*)?(\w+)',L[i])
    if not m: i+=1; continue
    ind=m.group(1) or ''
    j=i+1
    if ind:
        while not re.match(r'^    end\s*(%.*)?$',L[j]) or (j+1<len(L) and not re.match(r'^\s*$|^    function|^end|^    %|^function|^%',L[j+1])): j+=1
        body=L[i:j+1]; nxt=j+1
        body=[body[0],'    '+G]+body[1:]
    else:
        j=i+1
        while j<len(L) and not L[j].startswith('function '): j+=1
        body=L[i:j]; nxt=j
        while body and (body[-1].strip()=='' or body[-1].startswith('%')): body.pop()
    names.append(m.group(2)); out+=body; i=nxt
open(dst,'w',encoding='utf-8').write('\n'.join(out)+'\n'); print(len(names),'functions')
