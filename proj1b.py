import sys
from pathlib import Path

class Read_Genome:

  def __init__(self, ref, reads):
    self.ref=ref
    self.reads=reads

  def read_ref_genome(self):
    ref_sequence=[]
    with open(self.ref, "r") as file:
      for line in file:
        line=line.strip()
        if not line or line.startswith('>'):
          continue
        ref_sequence.append(line)
      return "".join(ref_sequence)
    


  def read_reads_genome(self):   
    reads_seq=[]
    header=None
    seq_parts=[]

    with open(self.reads, "r") as file:
      for line in file:
        line=line.strip()
        if not line:
          continue
        
        if line.startswith(">"):
          if header is not None:
            reads_seq.append((header, "".join(seq_parts)))
          header=line[1:]
          seq_parts=[]
        else:
          seq_parts.append(line)

      if header is not None:
        reads_seq.append((header, "".join(seq_parts)))
      return reads_seq


from collections import defaultdict 

#map each substring of length k in ref to its start position stored in list 
def kmer_index(ref, k,stride=1):
  index=defaultdict(list)
  ref_length=len(ref)
  for start in range (0,ref_length-k +1,stride):
    index[ref[start:start+k]].append(start) #map each substring of length k in ref to its start position
  return index  

  
#count how many positions in read do not match with corresponding positions in refrence when  read aligned at start position
def mismatch_count(ref:str, read: str, start:int):
  if start < 0 or start + len(read) > len(ref):
    return None #invalid start position or invalid substring position
  mismatch=0
  for i,val in enumerate(read):
    if ref[start+i] != val:
       mismatch+=1 #increment mismatch counter if values at index i are not same in ref and read
  return mismatch

#map where the read most likely comes from in refrence
def kmer_map_read(ref, read, k, index, seed_offsets, max_canidates=30, max_mismatches=8, min_seed_support=2):
  vote_support=defaultdict(int)
  read_length=len(read)
  #use seed and extend alignment
  #take kmer pieces from read
  for off in seed_offsets:
    if off + k > read_length:
      continue
    seed=read[off:off+k] #get kmers pieces from reads
    #look up all refrence positions where specific seed appears
    for hit in index.get(seed,[]):
      #seed occurs at hit in refrence 
      #seed taken from offset off in read
      #difference is read start position
      start=hit-off 
      if len(ref)- read_length >= start >=0:
        vote_support[start]+=1 #vote in support of base at position
  
  if not vote_support:
    return None
  
  candidates=sorted(vote_support.items(), key=lambda x:x[1], reverse=True) #sort start positions by number of votes 
  candidates= [start for start, support in candidates if support>= min_seed_support][:max_canidates] #keep best ones

  if not candidates:
    return None

  best_start=None
  best_mismatch=None
  for start in candidates:
    m=mismatch_count(ref,read,start)
    if m is None:
      continue
    if best_mismatch is None or m<best_mismatch:
      best_start=start
      best_mismatch=m #update best mismatch and best start values if find lesser mismatch value
      
  if best_start is None or best_mismatch > max_mismatches:
    return None
  return best_start, best_mismatch
    
    

map_base_int={'A':0, 'C':1, 'G':2, 'T':3}
#map base to integer value

#create pileup of reads for consensus algroithm
def construct_pileup():
  pileup=defaultdict(lambda: [0,0,0,0])
  return pileup
#how many reads support a base
# pileup[pos][0] #As at ref position at pos
# pileup[pos][1] #Cs at ref position at pos
# pileup[pos][2] #Gs at ref position at pos
# pileup[pos][3] #Ts at ref position at pos


# def add_read(pileup, read,start):
#   #read maps from start each base is vote for base in pileup
#   for pos, base in enumerate(read):
#     i=map_base_int.get(base) #at 0 A, 1 C,2 G, 3 T
#     if i is not None:
#       pileup[start+pos][i]+=1



def add_gap_aligned_read(pileup, ins_votes, del_votes, ops, abs_ref_start,len_ref):

  ref_pos= abs_ref_start

  pos=0
  while pos < len(ops):
    op, read_char, ref_char= ops[pos]

    if op=="Mismatch" or op=="Match":
      if 0<+ ref_pos < len_ref:
        i= map_base_int.get(read_char) 
        if i is not None:
          pileup[ref_pos][i]+=1
        ref_pos+=1
        pos+=1

    elif op=="Delete":
      del_start=ref_pos
      deleted_chars=[]
      while pos < len(ops) and ops[pos][0]=='Delete':
        deleted_chars.append(ops[pos][2])
        
        pos+=1
        ref_pos+=1 #no read base to vote
      deleted_seq="".join(deleted_chars)
      del_votes[(del_start, deleted_seq)]+=1

    elif op=="Insert":
      insert_start=ref_pos
      inserted_chars=[]
      while pos < len(ops) and ops[pos][0]=='Insert':
        if ops[pos][1] in ("A", "C", "G", "T"):
          inserted_chars.append(ops[pos][1])
        pos+=1
      if inserted_chars:
        inserted_seq="".join(inserted_chars)
        ins_votes[(insert_start, inserted_seq)]+=1

    else:
        pos+=1
    

      

class Smith_Waterman:

  def __init__(self,read,ref):
    self.read=read
    self.ref=ref


  def smith_waterman(self):
    row=len(self.read)+1
    col=len(self.ref)+1
    H=[[0]*col for _ in range(row)]
    P=[[0]*col for _ in range(row)]

    match= 2
    mismatch=-1
    indel=-2

    best_score=0
    best_i=0
    best_j=0

    
    diag_matchsub=1
    up_ins=2
    left_del=3

    for i in range(1, row):
      for j in range(1,col):
        diag_score=H[i-1][j-1] + (match if self.read[i-1]==self.ref[j-1] else mismatch)
        up_score=H[i-1][j] + indel 
        left_score=H[i][j-1] + indel


        best = 0
        ptr=0
        
        if diag_score > best:
          best=diag_score
          ptr=diag_matchsub
        if up_score > best:
          best=up_score
          ptr=up_ins
        if left_score > best:
          best=left_score
          ptr=left_del

        H[i][j]=best
        P[i][j]=ptr

        if best > best_score:
          best_score= best
          best_i, best_j= i,j
    return best_i, best_j, H, P


  def backtracking(self, best_i, best_j, H, P):
    i,j= best_i, best_j
    align_read=[]
    align_ref=[]
    ops=[]
    diag_matchsub=1
    up_ins=2
    left_del=3

    while i >0 and j>0 and H[i][j]>0 and P[i][j]!=0:

      step=P[i][j]

      if step==diag_matchsub:
        a=self.read[i-1]
        b=self.ref[j-1]

        align_read.append(a)
        align_ref.append(b)

        ops.append(("Match" if a==b else "Mismatch", a,b))
        i-=1
        j-=1

        

      elif step==up_ins:
        a=self.read[i-1]

        align_read.append(a)
        align_ref.append("_")

        i-=1

        ops.append(("Insert",a, None))

      elif step==left_del:
        b=self.ref[j-1]

        align_read.append("_")
        align_ref.append(b)

        j-=1

        ops.append(("Delete",None,b))

    align_read.reverse()
    align_ref.reverse()
    ops.reverse()

    start_ref_str2=j #j traceback stopped

    return ops, start_ref_str2




    






    





int_to_base=['A', 'C', 'G', 'T']
#map integers to base

def consensus(ref, pileup, min_depth=4, min_alt_threshold=.5):
  #min depth how many reads cover position
  snps=[]
  for pos, counts in pileup.items():
    depth=sum(counts)
    if depth < min_depth:
      continue
      #skip position
    ref_base=ref[pos]
    maj_index=max(range(4), key=lambda i: counts[i])
    alt_base= int_to_base[maj_index]

    if alt_base != ref_base and counts[maj_index] / depth >= min_alt_threshold:
      snps.append((pos,ref_base,alt_base))
  snps.sort(key=lambda x: x[0])
  return snps   


def main():

  
  
  if len(sys.argv) < 3:
    print("Usage: python project1a.py <ref.fasta> <read.fasta> [output.csv]", file=sys.stderr)
    sys.exit(2)
  
  
  ins_votes=defaultdict(int)
  del_votes=defaultdict(int)

  ref_path=sys.argv[1]  
  reads_path=sys.argv[2]
  output_path=sys.argv[3] if len(sys.argv) >=4 else "predictions.csv"

  inputs=Read_Genome(ref_path,reads_path)

  ref=inputs.read_ref_genome()
  reads=inputs.read_reads_genome()
  
  k=15
  idx=kmer_index(ref,k, stride=5)
  mapped_count=0
  pileup=construct_pileup()

  

  for header, read in reads:
    seed_offsets=range(0,len(read)-k+1,3)
    result= kmer_map_read(ref, read, k, idx, seed_offsets=seed_offsets, max_mismatches=8, min_seed_support=2)
    if result is None:
      continue
    start, mismatch=result

    if mismatch is None or mismatch > 12:
      continue

    padding=20
    window_start=max(0,start-padding)
    window_end=min(len(ref), start + len(read)+ padding)
    ref_window= ref[window_start:window_end]

    sw=Smith_Waterman(read, ref_window)

    best_score_i, best_score_j, H, P= sw.smith_waterman()

    ops, ref_start= sw.backtracking(best_score_i, best_score_j, H, P)

    abs_ref_start=window_start+ref_start

    add_gap_aligned_read(pileup, ins_votes, del_votes, ops, abs_ref_start, len(ref))


    mapped_count+=1
  print("mapped: ", mapped_count)
  snps=consensus(ref,pileup,min_depth=4, min_alt_threshold=.7)

  min_indel_threshold=3



  insert_calls=sorted([(pos,seq) for (pos,seq), c in ins_votes.items() if c >= min_indel_threshold])
  delete_calls=sorted([(pos,seq) for (pos,seq), c in del_votes.items() if c>= min_indel_threshold])

  with open(output_path,"w") as file:
    for pos,r,a in snps:
      file.write(f">S{pos} {r} {a}\n")
    for pos, seq in insert_calls:
      file.write(f">I{pos} {seq}\n")
    for pos,seq in delete_calls:
      file.write(f">D{pos} {seq}\n")
    

if __name__=="__main__":
  main()