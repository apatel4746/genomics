
import sys
from pathlib import Path
from collections import Counter, defaultdict

#if any issues may be because of sorting stuff just remove it note to future me
# run project with this command bash runproject.sh project2a_spectrum.fasta predictions.csv

def read_ref_genome(path):
  ref_sequence=[]
  with open(path, "r") as file:
    for line in file:
      line=line.strip()
      if not line or line.startswith('>'):
        continue
      ref_sequence.append(line)
    return "".join(ref_sequence)
  


def read_reads_genome(path):   
  reads_seq=[]
  header=None
  seq_parts=[]

  with open(path, "r") as file:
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

def de_bruijn(kmers_counts):
  graph=defaultdict(list) #adjacency list
  nodes=set()
  for kmer,count in kmers_counts:
    prefix=kmer[:-1] #extract prefix and suffix
    suffix=kmer[1:]
    graph[prefix].extend([suffix]*count) #add directed edge using suffix using multiplicity
    nodes.add(prefix) #add prefix and suffix into visited nodes set
    nodes.add(suffix)

  #so nodes with outdegree zero exist
  for node in nodes:
    graph.setdefault(node,[])

  return graph

def find_start(graph):
  indeg=defaultdict(int) #map node to its indegree
  outdeg=defaultdict(int) #map node to its outdegree
  nodes=set(graph.keys()) #nodes are the keys to the adjacency list created by de bruijn

  for curr_node,edges in graph.items():
    outdeg[curr_node]+=len(edges) #update out-degree of current node
    for edge in edges:
      indeg[edge]+=1 #from outgoing edges from current node process the indegree of those nodes
      nodes.add(edge)
  
  #set default values for each node
  for node in nodes:
    indeg.setdefault(node,0)
    outdeg.setdefault(node,0)
    graph.setdefault(node,[])
  
  #if out degree - in degree of node is one found start
  for node in sorted(nodes):
    if outdeg[node]-indeg[node]==1:
      return node
  
  #if outdegree of node is greater than 0 if did not return for one above return node
  for node in sorted(nodes):
    if outdeg[node] >0:
      return node
  
  return None


def node_degree(graph):
  indeg=defaultdict(int) #map node to its indegree
  outdeg=defaultdict(int) #map node to its outdegree
  nodes=set(graph.keys()) #nodes are the keys to the adjacency list created by de bruijn

  for curr_node,edges in graph.items():
    uniq=set(edges)
    outdeg[curr_node]+=len(uniq) #update out-degree of current node
    for edge in uniq:
      indeg[edge]+=1 #from outgoing edges from current node process the indegree of those nodes
      nodes.add(edge)
  
  #set default values for each node
  for node in nodes:
    indeg.setdefault(node,0)
    outdeg.setdefault(node,0)
    graph.setdefault(node,[])
  
  return indeg, outdeg, nodes



def eulerian_path(graph,start):
  curr_path=[start]#current walk stack begins at start
  path=[] #eulerian path to return

  #loop as current path is nonempty
  while curr_path:
    curr_node=curr_path[-1] #get current node and its incoming edge
    if graph[curr_node]:
      #if current node is in the graph pick an edge to traverse and add to current path
      nxt_node=graph[curr_node].pop() #use one edge from graph to traverse path
      curr_path.append(nxt_node)
    else:
      #pop the node from the stack and add to final path
      node =curr_path.pop() 
      path.append(node)
    
  path.reverse()
  return path




def get_contigs(graph,build_genome):
  indeg, outdeg, nodes=node_degree(graph)
  g={node: neighbors[:] for node, neighbors in graph.items()}
  contigs=[]
  path=[]

#case 1 when non-branching path start at junction nodes
  for node in nodes:
    if outdeg[node]>0 and not (indeg[node]==1 and outdeg[node]==1):
      while g[node]:
        curr_node=g[node].pop() #visit node's neighbor
        path=[node,curr_node] #add edge to path
        while((indeg[curr_node]==1 and outdeg[curr_node]==1) and g[curr_node]):
          #loop as next neighbor node exists and add to path
          nxt=g[curr_node].pop() 
          path.append(nxt)
          curr_node=nxt
        contigs.append(build_genome(path)) #convert path to string

  #case 2 junction nodes don't exist -> isolated linear cycle
  for node in nodes:
    if((indeg[node]==1 and outdeg[node]==1) and g[node]):
      curr_node=g[node].pop() #visit node's neighbor
      path=[node,curr_node] #add to path

      while curr_node!=node and g[curr_node]:
        #loop as next neighbor node exists
        nxt=g[curr_node].pop()
        path.append(nxt)
        curr_node=nxt
      contigs.append(build_genome(path))#convert path to string
  return contigs



def generate_kmers(reads,k):
  kmers={} #generate kmers and map kmers to number of occurrences
  for head, read in reads:
    for i in range(len(read)-k+1):
      kmer=read[i:i+k]
      kmers[kmer]=kmers.get(kmer,0)+1
  return kmers

def filter_kmers(kmers, min_count=1):
  #filter rare kmers
  return{kmer: count for kmer, count in kmers.items() if count >= min_count}

#get spectrum from reads
def generate_spectrum(kmers):
  spectrum=[]
  for kmer, count in kmers.items():
    spectrum.extend([kmer] * count) #add kmer to list count times
  return spectrum

#build genome from path generate by traversal
def build_genome(path):
  if not path:
    return ""
  genome=path[0]
  for node in path[1:]:
    genome+=node[-1]
  return genome

#map each substring of length k in ref to its start position stored in list 
def kmer_index(ref, k):
  index=defaultdict(list)
  ref_length=len(ref)
  for start in range (ref_length-k +1):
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

#map where read aligns with assembled genome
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

    
def main():
  if len(sys.argv) < 3:
    print("Usage: python project2a.py <spectrum.fasta> <read.fasta> [output.csv]", file=sys.stderr)
    sys.exit(2)

  reads_path=sys.argv[1] 
  output_path=sys.argv[2]
  ref_path=sys.argv[3] if len(sys.argv) >=4 else None

  records=read_reads_genome(reads_path)

  k=20
  kmers_for_reads=generate_kmers(records,k)
  kmers=filter_kmers(kmers_for_reads, min_count=2)

  
  graph=de_bruijn(kmers.items())
 

  contigs=get_contigs(graph, build_genome)
  
  SEP="N"*50
  assembled_genome=SEP.join(sorted(contigs,key=len,reverse=True))

  if not assembled_genome:
    open(output_path, "w").close()
    return


  k_map=10
  idx=kmer_index(assembled_genome, k_map)
  
  seed_offsets=tuple(range(0,50 - k_map +1,4))


  mapped_count=0
  BIG=10**18
  mapped=[]


  for header, read in records:
    result= kmer_map_read(
      assembled_genome, read, k_map, idx, 
      seed_offsets=seed_offsets,
      max_canidates=200, 
      max_mismatches=14, 
      min_seed_support=1
      )
    if result is None:
      pos=BIG
    else:
      pos, mismatch=result
    mapped.append((header,pos))
   





  mapped.sort(key=lambda x:x[1])
  


  with open(output_path, "w") as file:
    for header, pos in mapped:
      file.write(f">{header}\t{pos}\n")




if __name__=="__main__":
  main()