#!/usr/bin/env python3
"""Fresh-process wall/RSS measurement; executable runtime receives empty PATH."""
import json,pathlib,resource,subprocess,sys,time
out=pathlib.Path(sys.argv[1]);start=time.monotonic();q=subprocess.run(sys.argv[2:],capture_output=True,text=True,env={'PATH':''});out.write_text(json.dumps({'exit':q.returncode,'seconds':time.monotonic()-start,'max_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'stderr':q.stderr},indent=2)+'\n');raise SystemExit(q.returncode)
