#!/usr/bin/env python3
import pyhmmer, time
hmm_path='/data/ref/hmm115/88/BtSULT.hmm'
faa_path='/data/ref/uhgp-90/uhgp-90.faa'
t=time.time()
with pyhmmer.plan7.HMMFile(hmm_path) as fh:
    hmm=next(fh)
print('HMM loaded:', hmm.name, flush=True)
n_hit=0
with pyhmmer.easel.SequenceFile(faa_path, digital=True, alphabet=pyhmmer.easel.Alphabet.amino()) as sf:
    for tophits in pyhmmer.hmmsearch(hmm, sf, E=1e-3, threads=16):
        for h in tophits:
            n_hit+=1
print('DONE elapsed=%.1fs hits=%d' % (time.time()-t, n_hit), flush=True)
