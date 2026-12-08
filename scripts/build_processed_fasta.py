import sys
seqs={}
for f in sys.argv[1:3]:
    name=None
    for l in open(f):
        l=l.strip()
        if l.startswith(">"):
            h=l[1:]; name=h.split("|")[1] if "|" in h else h.split()[0]; seqs[name]=""
        elif l: seqs[name]+=l
out=open(sys.argv[4],"w")
for line in open(sys.argv[3]):
    lab,acc=line.split()
    s=seqs[acc]; out.write(f">{lab}\n"+"\n".join(s[i:i+60] for i in range(0,len(s),60))+"\n")
    print(lab,acc,len(s))
