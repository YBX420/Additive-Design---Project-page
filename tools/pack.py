import gzip, base64, sys
imp, th, out = sys.argv[1:4]
enc = lambda f: base64.b64encode(gzip.compress(open(f, "rb").read(), 9)).decode()
with open(out, "w", newline="\n") as o:
    o.write('const impactData = "' + enc(imp) + '";\n')
    o.write('const thermalData = "' + enc(th) + '";\n')
