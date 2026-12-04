# -*- coding: utf-8 -*-

import igraph as ig
import sys
import os
from .utils import load_gene_names
from .params import (check_damping, check_rwr_threshold, parse_kde_cutoff,
                     parse_fisher_geneset, resolve_layer_path, geneset_folder,
                     check_support_folder)
from .utils import add_trailing_slash
from .utils import convert_result
from .load_seeds import load_seeds
from .network_rwr import rwr_values
from .network_rwr import pvalue_split
from .ego import ego_filtering
from .ego2module import merge_egos
from .generate_net import generate_nets



# one liner function of phuego package.
def phuego(support_data_folder, res_folder, input_file, fisher_geneset, 
           fisher_threshold, fisher_background, layer_division, 
           layer_definition_path, ini_pos, ini_neg, damping_seed_propagation, 
           damping_ego_decomposition, damping_module_detection, kde_cutoff,
           rwr_threshold,semsim, use_existing_rwr = False, convert2folder = False, 
           include_isolated_egos_in_KDE_net=False, net_format="ncol",):
       
    """
    Formatting and validating user input.
    """
    support_data_folder = add_trailing_slash(support_data_folder)
    res_folder = add_trailing_slash(res_folder)

    check_damping("damping_seed_propagation", damping_seed_propagation)
    check_damping("damping_ego_decomposition", damping_ego_decomposition)
    check_damping("damping_module_detection", damping_module_detection)
    check_rwr_threshold(rwr_threshold)
    kde_cutoff = parse_kde_cutoff(kde_cutoff)
    fisher_geneset = parse_fisher_geneset(fisher_geneset)

    """
    Create support data paths.
    """
    # ID mapping
    uniprot_to_gene_path = support_data_folder + "uniprot_to_gene.tab"
    # Layer definition: None means all seeds are kept in one layer.
    layer_path = resolve_layer_path(layer_division, support_data_folder, layer_definition_path)
    # Networks
    network_path = support_data_folder + f"networks/{semsim}.txt"
    network_raw_path = support_data_folder + f"networks/{semsim}_raw.txt"
    network_random_path = support_data_folder + f"networks/{semsim}_random/"
    # Semantic similarity
    sim_mean_std_path = support_data_folder + f"{semsim}_mean_std.txt"
    sim_all_folder_path = support_data_folder + f"{semsim}_sim/"
    # Genesets.
    geneset_path = geneset_folder(support_data_folder, fisher_background)
    check_support_folder(support_data_folder, semsim, layer_path, geneset_path, fisher_geneset)
    if not os.path.isfile(input_file):
        sys.exit(f"Input file not found: {input_file}")
    os.makedirs(res_folder, exist_ok=True)
    # Written by the optimal KDE search; start fresh when a result folder is reused.
    if os.path.exists(res_folder + "optimization_results.txt"):
        os.remove(res_folder + "optimization_results.txt")

    """
    Load network.
    """
    network = ig.Graph.Read_Ncol(network_path, weights=True, directed=False)
    graph_nodes=network.vs["name"]
    
    network_raw = ig.Graph.Read_Ncol(network_raw_path, weights=True, directed=False)
    graph_nodes_raw = network_raw.vs["name"]
    
    """
    Load uniprot ID to gene name mapping.
    """
    uniprot_to_gene=load_gene_names(uniprot_to_gene_path)
    
    """
    Load seeds.
    """
    seeds_pos,seeds_neg,seeds,layer1_name,layer2_name,zscores_global,ssim = load_seeds(
        layer_path=layer_path,
        sim_mean_std_path=sim_mean_std_path,
        sim_all_folder_path=sim_all_folder_path,
        input_file=input_file,
        graph_nodes=graph_nodes,
        )

    """
    Random walk with restart
    """
    # On genuine and randomized netowrk.
    # TIME CONSUMING: skip and use existing result by 'use_existing_rwr = True'
    if(use_existing_rwr):
        pass
    else:
        rwr_values(network=network, 
                   graph_nodes=graph_nodes,
                   ini_pos=ini_pos,
                   ini_neg=ini_neg,
                   seeds=seeds,
                   layer1_name=layer1_name,
                   layer2_name=layer2_name,
                   seeds_pos=seeds_pos,
                   seeds_neg=seeds_neg,
                   network_path=network_path,
                   network_random_path=network_random_path,
                   damping_seed_propagation=damping_seed_propagation,
                   res_folder=res_folder,
                   )


    """
    Split the pvalues.
    """
    # pvalue tables are imported from file in res_folder.
    pvalues_pos, pvalues_neg = pvalue_split(res_folder=res_folder,
                                            seeds=seeds,
                                            graph_nodes=graph_nodes,
                                            fisher_threshold=fisher_threshold,
                                            fisher_geneset=fisher_geneset,
                                            uniprot_to_gene=uniprot_to_gene,
                                            geneset_path=geneset_path,
                                            rwr_threshold=rwr_threshold,
                                            )

    """
    EGO.
    """
    if pvalues_pos:
        nodes_kde_pos, all_nodes_pos = ego_filtering(network=network,
                                                     pval=pvalues_pos,
                                                     seeds=seeds_pos,
                                                     sim=ssim,
                                                     zscores_global=zscores_global,
                                                     kde_cutoff=kde_cutoff,
                                                     direction="increased",
                                                     uniprot_to_gene=uniprot_to_gene,
                                                     res_folder=res_folder,
                                                     geneset_path=geneset_path,
                                                     fisher_geneset=fisher_geneset,
                                                     fisher_threshold=fisher_threshold,
                                                     damping_ego_decomposition=damping_ego_decomposition,
                                                     )
    if pvalues_neg:
        nodes_kde_neg, all_nodes_neg = ego_filtering(network=network,
                                                     pval=pvalues_neg,
                                                     seeds=seeds_neg,
                                                     sim=ssim,
                                                     zscores_global=zscores_global,
                                                     kde_cutoff=kde_cutoff,
                                                     direction="decreased",
                                                     uniprot_to_gene=uniprot_to_gene,
                                                     res_folder=res_folder,
                                                     geneset_path=geneset_path,
                                                     fisher_geneset=fisher_geneset,
                                                     fisher_threshold=fisher_threshold,
                                                     damping_ego_decomposition=damping_ego_decomposition,
                                                     )
    
    """
    Module.
    """  
    try:
       if all_nodes_pos:
           merge_egos(network=network_raw, kde_cutoff=kde_cutoff,
                      res_folder=res_folder, uniprot_to_gene=uniprot_to_gene,
                      direction="increased", supernodes=nodes_kde_pos,
                      all_nodes=all_nodes_pos, geneset_path=geneset_path,
                      fisher_geneset=fisher_geneset, fisher_threshold=fisher_threshold,
                      damping_module_detection=damping_module_detection,
                      )
    except NameError:
       print(f"No node is significantly propagated during rwr of increased seed nodes. To confirm, length of pvalues_pos is {len(pvalues_pos)}")

    try:       
       if all_nodes_neg:
           merge_egos(network=network_raw, kde_cutoff=kde_cutoff,
                      res_folder=res_folder, uniprot_to_gene=uniprot_to_gene,
                      direction="decreased", supernodes=nodes_kde_neg,
                      all_nodes=all_nodes_neg, geneset_path=geneset_path,
                      fisher_geneset=fisher_geneset, fisher_threshold=fisher_threshold,
                      damping_module_detection=damping_module_detection,
                      )
    except NameError:
       print(f"No node is significantly propagated during rwr of decreased seed nodes. To confirm, length of pvalues_neg is {len(pvalues_neg)}")
           
    """
    Output CytoScape compatible network files.
    """
    generate_nets(res_folder=res_folder,
                  network=network_raw,
                  uniprot_to_gene=uniprot_to_gene,
                  kde_cutoff=kde_cutoff,
                  rwr_threshold=rwr_threshold,
                  include_isolated_egos_in_KDE_net=include_isolated_egos_in_KDE_net,
                  net_format=net_format,
                  )
    
    """
    Convert results if required.
    """
    if(convert2folder):
           convert_result(res_folder=res_folder,
                          kde_cutoff=kde_cutoff,
                          net_format=net_format,
                          )