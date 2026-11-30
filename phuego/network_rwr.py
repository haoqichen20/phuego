# -*- coding: utf-8 -*-

import numpy as np
import igraph as ig
from .utils import fisher_test
#from utils import fisher_test

def layer_pageranks(network, seeds, seeds_pos, seeds_neg, ini_pos, ini_neg, damping):
    """
    Personalised pagerank from the seeds of each of the 6 layers (3 increased,
    3 decreased). Returns a (6, number of nodes) array in the order of
    network.vs. Nodes in ini_pos (ini_neg) are removed from the network when
    propagating the increased (decreased) layers and get a score of 0.
    The input network is never modified.
    """
    rwr=np.zeros((6,network.vcount()),dtype=float)
    removed={"pos": [] if ini_pos[0]=="False" else ini_pos,
             "neg": [] if ini_neg[0]=="False" else ini_neg}
    graphs={}
    for layer, layer_seeds in enumerate(seeds):
        if len(layer_seeds)==0:
            continue
        direction="pos" if layer<=2 else "neg"
        if direction not in graphs:
            to_delete=[v.index for v in network.vs.select(name_in=removed[direction])]
            if to_delete:
                graph=network.copy()
                graph.delete_vertices(to_delete)
                # delete_vertices keeps the relative order of the remaining vertices.
                kept=np.setdiff1d(np.arange(network.vcount()), to_delete)
            else:
                graph=network
                kept=None
            graphs[direction]=(graph, kept)
        graph, kept=graphs[direction]
        seed_values=seeds_pos if direction=="pos" else seeds_neg
        reset_vertex=np.zeros(graph.vcount())
        for v in graph.vs.select(name_in=layer_seeds):
            reset_vertex[v.index]=seed_values[v["name"]]
        pagerank=np.array(graph.personalized_pagerank(reset=reset_vertex, directed=False,
                                                      damping=damping, weights='weight',
                                                      implementation='prpack'))
        if kept is None:
            rwr[layer]=pagerank
        else:
            rwr[layer, kept]=pagerank
    return rwr


def rwr_values(network, graph_nodes, ini_pos, ini_neg, seeds, layer1_name, layer2_name, seeds_pos, 
               seeds_neg, network_path, network_random_path, damping_seed_propagation, res_folder):
    
    """
    Initilize data structure for storing rwr results.
    """
    # empirical_rwr: [2-dim array] raw pagerank values, in all 6 layers for all nodes.
    # empirical_values: [dictionary] raw pagerank values, in all 6 layers for each node.
    # pvalues: [dictionary] rank of raw pagerank values against all randomized network, in all 6 layers for each node.
    number_of_nodes=network.vcount()
    empirical_rwr=np.zeros((6,number_of_nodes),dtype=float)
    empirical_values={}
    pvalues={}
    for i in network.vs:
        pvalues[i["name"]]=np.zeros(6,dtype=int)
        empirical_values[i["name"]]=np.zeros(6,dtype=float)

    """
    Perform raw pagerank on the reference network.
    """
    # Nodes listed in ini_pos/ini_neg are removed from the network while
    # propagating the increased/decreased seeds respectively.
    empirical_rwr=layer_pageranks(network, seeds, seeds_pos, seeds_neg,
                                  ini_pos, ini_neg, damping_seed_propagation)

    # Populate array-format result into dict-format result.
    for i in enumerate(empirical_rwr.T):
        empirical_values[graph_nodes[i[0]]]=i[1]


    """
    Perform pageranks on the randomised network.
    """
    for ii in range(1000):
        network_random = ig.Graph.Read_Ncol(network_random_path+str(ii)+".txt", weights=True, directed=False)
        nodes=network_random.vs["name"]
        random_rwr=layer_pageranks(network_random, seeds, seeds_pos, seeds_neg,
                                   ini_pos, ini_neg, damping_seed_propagation).T
        for i in enumerate(nodes):
            pvalues[i[1]]=np.add(pvalues[i[1]],np.greater(empirical_values[i[1]],random_rwr[i[0]]))

    '''
    Output.
     '''
    #writing the results for global propagation
    f1=open(res_folder+"rwr_scores.txt","w")
    title = (
        f"uniprotid\t"
        f"increased_{layer1_name}\tincreased_{layer2_name}\tincreased_other\t"
        f"decreased_{layer1_name}\tdecreased_{layer2_name}\tdecreased_other\n"
    )
    f1.write(title)
    for i in empirical_values:
        f1.write(i+"\t"+"\t".join(map(str,empirical_values[i]))+"\n")
    f1.close()
    
    f1=open(res_folder+"pvalues.txt","w")
    f1.write(title)
    for i in pvalues:
        f1.write(i+"\t"+"\t".join(map(str,pvalues[i]))+"\n")
    f1.close()
    
    f1=open(res_folder+"start_seeds.txt","w")
    f1.write('uniprotid\tLFC_value\n')
    for i in seeds[0]+seeds[1]+seeds[2]:
        f1.write(i+"\t"+str(seeds_pos[i])+"\n")

    for i in seeds[3]+seeds[4]+seeds[5]:
        f1.write(i+"\t"+str(-seeds_neg[i])+"\n")
    f1.close()


# Obtain the significant rwr nodes according to pvalues.txt, and split into increased/decreased nodes.
def pvalue_split(res_folder, seeds, graph_nodes, rwr_threshold,
                 fisher_threshold, fisher_geneset, uniprot_to_gene, geneset_path):
    '''
    Separate the pvalues for upregulated/downregulated nodes.
    '''
    pvalues_pos=[]
    pvalues_neg=[]
 
    f1=open(res_folder+"pvalues.txt")
    seq=f1.readline()
    seq=f1.readline()
    #the pvalues need to be a parameter for the users  
    while(seq!=""):
        seq=seq.strip().split("\t")
        seq[1:]=np.array(seq[1:],float)
        if max(seq[1:4]) > 1000 - rwr_threshold*1000:
            pvalues_pos.append(seq[0])
        if max(seq[4:]) > 1000 - rwr_threshold*1000:
            pvalues_neg.append(seq[0])
        seq=f1.readline()

    pvalues_pos=sorted(set(pvalues_pos+seeds[0]+seeds[1]+seeds[2]))
    pvalues_neg=sorted(set(pvalues_neg+seeds[3]+seeds[4]+seeds[5]))
    #perfrom fishertest on the seeds and rwr nodes

    fname = "increased_rwr_fisher"
    fisher_test(protein_list=pvalues_pos,
                starting_proteins=sorted(set(seeds[0]+seeds[1]+seeds[2])),
                fname=fname,
                threshold=fisher_threshold,
                component=fisher_geneset,
                path_def=res_folder,
                uniprot_to_gene=uniprot_to_gene,
                geneset_path=geneset_path,
                )
    fname = "decreased_rwr_fisher"
    fisher_test(protein_list=pvalues_neg,
            starting_proteins=sorted(set(seeds[3]+seeds[4]+seeds[5])),
            fname=fname,
            threshold=fisher_threshold,
            component=fisher_geneset,
            path_def=res_folder,
            uniprot_to_gene=uniprot_to_gene,
            geneset_path=geneset_path,
            )
    fname = "increased_seed_fisher"
    fisher_test(protein_list=sorted(set(seeds[0]+seeds[1]+seeds[2])),
            starting_proteins=sorted(set(seeds[0]+seeds[1]+seeds[2])),
            fname=fname,
            threshold=fisher_threshold,
            component=fisher_geneset,
            path_def=res_folder,
            uniprot_to_gene=uniprot_to_gene,
            geneset_path=geneset_path,
        )
    fname = "decreased_seed_fisher"
    fisher_test(protein_list=sorted(set(seeds[3]+seeds[4]+seeds[5])),
            starting_proteins=sorted(set(seeds[3]+seeds[4]+seeds[5])),
            fname=fname,
            threshold=fisher_threshold,
            component=fisher_geneset,
            path_def=res_folder,
            uniprot_to_gene=uniprot_to_gene,
            geneset_path=geneset_path,
        )

    
    '''
    Separate the rwr_scores for upregulated/downregulated nodes.
    '''
    f1=open(res_folder+"rwr_scores.txt")
    rwr_pos={}
    rwr_neg={}
    seq=f1.readline()
    seq=f1.readline()
    while(seq!=""):
        seq=seq.strip().split("\t")
        rwr_pos[seq[0]]=np.mean(np.array(seq[1:4],float))
        rwr_neg[seq[0]]=np.mean(np.array(seq[4:],float))
        seq=f1.readline()

    '''
    Force node assignment to be unique (either up- or down-regulated).
    '''
    common=sorted(set(pvalues_pos).intersection(pvalues_neg))
    remove_from_pos=[]
    remove_from_neg=[]
    for i in common:
        if rwr_pos[i]<rwr_neg[i]:
            remove_from_pos.append(i)
        if rwr_neg[i]<rwr_pos[i]:
            remove_from_neg.append(i)

    pvalues_pos=sorted(set(pvalues_pos).difference(remove_from_pos))
    pvalues_neg=sorted(set(pvalues_neg).difference(remove_from_neg))

    pvalues_pos=sorted(set(pvalues_pos).intersection(graph_nodes))
    pvalues_neg=sorted(set(pvalues_neg).intersection(graph_nodes))
    
    return(pvalues_pos, pvalues_neg)
