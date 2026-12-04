# -*- coding: utf-8 -*-

from .utils_CLI import load_test_example
from .utils_CLI import GroupedOptions
from .phuego import phuego
from .phuego_mock import phuego_mock
import click

VERSION = '2.0.0'

# changes the default parameters to -h and --help instead of just --help
CONTEXT_SETTINGS = dict(help_option_names=['-h', '--help'])

@click.group(context_settings=CONTEXT_SETTINGS)
@click.version_option(version=VERSION, prog_name='phuEGO', message='%(prog)s version %(version)s')
def cli():
    """phuEGO documentation: https://phuego.readthedocs.io/en/latest/index.html"""
    pass

def register_command(command_func):
    """Decorator to register commands with the CLI."""
    cli.add_command(command_func)
    return command_func

def grouped_options(**groups):
    """Decorator to attach grouped options metadata to a command function."""
    def wrapper(func):
        func.grouped_options = groups
        return func
    return wrapper



@register_command
@click.command(cls=GroupedOptions)
@grouped_options(
    PATHS=['support_folder','result_folder'],
    SEED_PROPAGATION=['damping_seed','rwr_threshold'],
    EGO_DECOMPOSITION_CLUSTERING=['damping_ego','kde_cutoff', 'damping_module'],
    FISHER_TEST=['fisher_geneset', 'fisher_threshold', 'fisher_background'],
    OUTPUT=['net_format', 'convert2folder']
)
# Input/Output.
@click.option("--support_folder", "-sf", type=str, 
              help="Folder that stores support data.")
@click.option("--result_folder", "-rf", type=str, 
              help="Folder that stores phuEGO result.")
# Seed propagation.
@click.option("--damping_seed", "-ds", default=0.85, type=float, 
              help=("Damping factor of pagerank algorithm for seeds propagation,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--rwr_threshold", "-rt", default=0.05, type=float, 
              help=("Threshold of statistical significance for propagated nodes."
                    " Float number within range [0.01, 0.1]"
                    " [Default: 0.05]"))
# Ego decomposition and clustering.
@click.option("--damping_ego", "-de", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for ego decomposition,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--kde_cutoff", "-k", type=str, default="optimal", 
               help=("Kernel Density Estimation (KDE) cutoff value for removing" 
                     " nodes in ego network that are less similar to seed." 
                     " By default phuEGO searches for the optimal value. Additionally"
                     " it can be any set of float numbers within [0.5-0.95],"
                     " written as a list (comma-separated) or as a range (min-max),"
                     " rounded to two decimal places. [Example: optimal,0.75,0.82-0.95,"
                     " Default: optimal]"))
@click.option("--damping_module", "-dm", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for module detection,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
# Fisher test.
@click.option("--fisher_geneset", "-fg", type=str, default="K", 
               help=("Gene sets of biological databases to be used to annotate"
                     " the extracted sub-networks and modules. They should be a"
                     " subset of P,F,C,K,R,RT,D,B,KDi,KDr,Dc, provided as a list (comma-separated)."
                     " Options: P: GO biological process, F: GO molecular function,"
                     " C: GO cellular component, K: KEGG pathways,"
                     " R: Reactome (only leaf terms), RT: Reactome, D: DisGeNET,"
                     " B: Bioplanet, KDi: KEGG disease, KDr: KEGG drug,"
                     " Dc: DisGeNET (curated). [Example: C,F,D,P,K, Default: K]"))
@click.option("--fisher_threshold", "-ft", default=0.05, type=float,
              help=("Threshold of statistical significance of gene set enrichment analysis"
                    " [Default: 0.05]")) 
@click.option("--fisher_background", "-fb", default="intact", type=str,
              help=("Background of gene set enrichment analysis,"
                    " either 'intact' or 'proteome'. [Default: 'intact']"))
# Output configuration.
@click.option("--net_format", "-nf", default="graphml", type=str, 
              help=("file format of output network. Can be one of"
                    " 'edgelist', 'pajek', 'ncol', 'lgl', 'graphml', 'dimacs', 'gml', 'dot', 'leda'"
                    " [Default: 'graphml']"))
@click.option("--convert2folder/--dont_convert2folder", default=True, 
              help=("Should phuego organize result files into a folder structure?"
                    " [Default: --convert2folder]"))
def mock(support_folder, result_folder, damping_seed, rwr_threshold, 
         damping_ego, kde_cutoff, damping_module, fisher_geneset, 
         fisher_threshold, fisher_background, net_format, convert2folder):
    """
    Perform a mock run with test dataset. p value of seed propagation is estimated against 10 randomisation thus unreliable.
    """
    input_file, input_df = load_test_example()
    print("Run phuego_mock with test dataset, whose first few lines are: \n",input_df.head())

    # Mock run does not allow removing nodes from reference network.
    ini_pos = ["False"]
    ini_neg = ["False"]
    # Mock run does not allow reusing existing options.
    use_existing_rwr = False
    # Mock run does not allow excluding isolated egos.
    include_isolated_egos_in_kde_net = True

    phuego_mock(
        support_data_folder=support_folder,
        res_folder=result_folder,
        input_file=input_file,
        fisher_geneset=fisher_geneset,
        fisher_threshold=fisher_threshold,
        fisher_background=fisher_background,
        ini_pos=ini_pos,
        ini_neg=ini_neg,
        damping_seed_propagation=damping_seed,
        damping_ego_decomposition=damping_ego,
        damping_module_detection=damping_module,
        kde_cutoff=kde_cutoff,
        use_existing_rwr=use_existing_rwr,
        convert2folder=convert2folder,
        include_isolated_egos_in_KDE_net=include_isolated_egos_in_kde_net,
        net_format=net_format,
        )



@register_command
@click.command(cls=GroupedOptions)
@grouped_options(
    PATHS=['support_folder','result_folder'],
    SEED_PROPAGATION=['use_existing_rwr','damping_seed','rwr_threshold'],
    EGO_DECOMPOSITION_CLUSTERING=['damping_ego','kde_cutoff', 'damping_module'],
    FISHER_TEST=['fisher_geneset', 'fisher_threshold', 'fisher_background'],
    OUTPUT=['net_format', 'convert2folder']
)
# Input/Output.
@click.option("--support_folder", "-sf", type=str, 
              help="Folder that stores support data.")
@click.option("--result_folder", "-rf", type=str, 
              help="Folder that stores phuEGO result.")
# Seed propagation.
@click.option("--use_existing_rwr", "-ru", is_flag=True, 
              help=("Should phuego reuse existing network propagation results?"
                    " [Flag option. If unused, default is False]"))
@click.option("--damping_seed", "-ds", default=0.85, type=float, 
              help=("Damping factor of pagerank algorithm for seeds propagation,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--rwr_threshold", "-rt", default=0.05, type=float, 
              help=("Threshold of statistical significance for propagated nodes."
                    " Float number within range [0.01, 0.1]"
                    " [Default: 0.05]"))
# Ego decomposition and clustering.
@click.option("--damping_ego", "-de", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for ego decomposition,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--kde_cutoff", "-k", type=str, default="optimal", 
               help=("Kernel Density Estimation (KDE) cutoff value for removing" 
                     " nodes in ego network that are less similar to seed." 
                     " By default phuEGO searches for the optimal value. Additionally"
                     " it can be any set of float numbers within [0.5-0.95],"
                     " written as a list (comma-separated) or as a range (min-max),"
                     " rounded to two decimal places. [Example: optimal,0.75,0.82-0.95,"
                     " Default: optimal]"))
@click.option("--damping_module", "-dm", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for module detection,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
# Fisher test.
@click.option("--fisher_geneset", "-fg", type=str, default="K", 
               help=("Gene sets of biological databases to be used to annotate"
                     " the extracted sub-networks and modules. They should be a"
                     " subset of P,F,C,K,R,RT,D,B,KDi,KDr,Dc, provided as a list (comma-separated)."
                     " Options: P: GO biological process, F: GO molecular function,"
                     " C: GO cellular component, K: KEGG pathways,"
                     " R: Reactome (only leaf terms), RT: Reactome, D: DisGeNET,"
                     " B: Bioplanet, KDi: KEGG disease, KDr: KEGG drug,"
                     " Dc: DisGeNET (curated). [Example: C,F,D,P,K, Default: K]"))
@click.option("--fisher_threshold", "-ft", default=0.05, type=float,
              help=("Threshold of statistical significance of gene set enrichment analysis"
                    " [Default: 0.05]")) 
@click.option("--fisher_background", "-fb", default="intact", type=str,
              help=("Background of gene set enrichment analysis,"
                    " either 'intact' or 'proteome'. [Default: 'intact']"))
# Output configuration.
@click.option("--net_format", "-nf", default="graphml", type=str, 
              help=("file format of output network. Can be one of"
                    " 'edgelist', 'pajek', 'ncol', 'lgl', 'graphml', 'dimacs', 'gml', 'dot', 'leda'"
                    " [Default: 'graphml']"))
@click.option("--convert2folder/--dont_convert2folder", default=True, 
              help=("Should phuego organize result files into a folder structure?"
                    " [Default: --convert2folder]"))
def test(support_folder, result_folder, damping_seed, rwr_threshold, use_existing_rwr,
         damping_ego, kde_cutoff, damping_module, fisher_geneset, fisher_threshold, 
         fisher_background, net_format, convert2folder):
    """
    Perform a full run with test dataset.
    """
    input_file, input_df = load_test_example()
    print("Run phuego with test dataset, whose first few lines are: \n",input_df.head())

    # Test run does not allow removing nodes from reference network.
    ini_pos = ["False"]
    ini_neg = ["False"]
    # Test run does not allow excluding isolated egos.
    include_isolated_egos_in_kde_net = True
    # Test run does not allow defining layers.
    layer_division = "phos"
    layer_def_path = ""
    # Test run does not allow defining other semantic similarity.
    semsim = "gic"
    
    phuego(
        support_data_folder=support_folder,
        res_folder=result_folder,
        input_file=input_file,
        fisher_geneset=fisher_geneset,
        fisher_threshold=fisher_threshold,
        fisher_background=fisher_background,
        layer_division=layer_division,
        layer_definition_path=layer_def_path,
        ini_pos=ini_pos,
        ini_neg=ini_neg,
        damping_seed_propagation=damping_seed,
        damping_ego_decomposition=damping_ego,
        damping_module_detection=damping_module,
        rwr_threshold=rwr_threshold,
        semsim=semsim,
        kde_cutoff=kde_cutoff,
        use_existing_rwr=use_existing_rwr,
        convert2folder=convert2folder,
        include_isolated_egos_in_KDE_net=include_isolated_egos_in_kde_net,
        net_format=net_format,
        )



@register_command
@click.command(cls=GroupedOptions)
@grouped_options(
    PATHS=['support_folder','result_folder','input_file'],
    SEED_PROPAGATION=['layer_division','layer_def_path','ini_path','use_existing_rwr','damping_seed','rwr_threshold','semsim'],
    EGO_DECOMPOSITION_CLUSTERING=['damping_ego','kde_cutoff', 'damping_module'],
    FISHER_TEST=['fisher_geneset', 'fisher_threshold', 'fisher_background'],
    OUTPUT=['net_format', 'convert2folder', 'include_isolated_egos_in_kde_net']
)
# Input/Output.
@click.option("--support_folder", "-sf", type=str, 
              help="Folder that stores support data.")
@click.option("--result_folder", "-rf", type=str, 
              help="Folder that stores phuEGO result.")
@click.option("--input_file", "-i", type=str, 
              help="Path to user input file")
@click.option("--test_path", "-tpath", type=str, hidden=True,
              help="Deprecated alias of --input_file.")
# Seed propagation.
@click.option("--layer_division","-ld", default="phos", type=str,
              help=("""How to divide the seed nodes into layers.
                     \b\n'phos': divide seed nodes into tyrosine kinases, ser/thr kinases and others (phosphoproteomics);
                     \b\n'sc': divide seed nodes into receptors, transcription factors and others (single-cell);
                     \b\n'custom': use -ldpath to provide a text file with user-defined layer division;
                     \b\n'one': analyze the input data without layer division. [Default: \"phos\"]"""))
@click.option("--layer_def_path", "-ldpath", default="", type=str,
              help=("A text file with user-defined layer division."
                    " Required if -ld == \"custom\"."
                    " Refer to documentation to learn about formatting."
                    " [Default: \"\"]"))
@click.option("--ini_path", "-ipath", default="", type=str, 
              help=("The path of a csv file, that specify two sets of nodes to be"
                    " removed from reference network during propagation."
                    " [Default: \"\"]"))
@click.option("--use_existing_rwr", "-ru", is_flag=True, 
              help=("Should phuego reuse existing seeds network propagation results?"
                    " [Flag option. If unused, default is False]"))
@click.option("--damping_seed", "-ds", default=0.85, type=float, 
              help=("Damping factor of pagerank algorithm for seeds propagation,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--rwr_threshold", "-rt", default=0.05, type=float, 
              help=("Threshold of statistical significance for propagated nodes."
                    " Float number within range [0.01, 0.1]"
                    " [Default: 0.05]"))
@click.option("--semsim", "-ss", default="gic", type=str, 
              help=("The type of semantic similarity to use. The premade support"
                    " dataset provides \"gic\", \"resnikbma\" and \"consensus\";"
                    " the legacy slim dataset only provides \"gic\"."
                    " [Default: \"gic\"]"))
# Ego decomposition and clustering.
@click.option("--damping_ego", "-de", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for ego decomposition,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
@click.option("--kde_cutoff", "-k", type=str, default="optimal", 
               help=("Kernel Density Estimation (KDE) cutoff value for removing" 
                     " nodes in ego network that are less similar to seed." 
                     " By default phuEGO searches for the optimal value. Additionally"
                     " it can be any set of float numbers within [0.5-0.95],"
                     " written as a list (comma-separated) or as a range (min-max),"
                     " rounded to two decimal places. [Example: optimal,0.75,0.82-0.95,"
                     " Default: optimal]"))
@click.option("--damping_module", "-dm", default=0.85, type=float,
              help=("Damping factor of pagerank algorithm for module detection,"
                    " Float number within range [0.5, 0.95]"
                    " [Default: 0.85]"))
# Fisher test.
@click.option("--fisher_geneset", "-fg", type=str, default="K", 
               help=("Gene sets of biological databases to be used to annotate"
                     " the extracted sub-networks and modules. They should be a"
                     " subset of P,F,C,K,R,RT,D,B,KDi,KDr,Dc, provided as a list (comma-separated)."
                     " Options: P: GO biological process, F: GO molecular function,"
                     " C: GO cellular component, K: KEGG pathways,"
                     " R: Reactome (only leaf terms), RT: Reactome, D: DisGeNET,"
                     " B: Bioplanet, KDi: KEGG disease, KDr: KEGG drug,"
                     " Dc: DisGeNET (curated). [Example: C,F,D,P,K, Default: K]"))
@click.option("--fisher_threshold", "-ft", default=0.05, type=float,
              help=("Threshold of statistical significance of gene set enrichment analysis"
                    " [Default: 0.05]")) 
@click.option("--fisher_background", "-fb", default="intact", type=str,
              help=("Background of gene set enrichment analysis,"
                    " either 'intact' or 'proteome'. [Default: 'intact']"))
# Output configuration.
@click.option("--net_format", "-nf", default="graphml", type=str, 
              help=("file format of output network. Can be one of"
                    " 'edgelist', 'pajek', 'ncol', 'lgl', 'graphml', 'dimacs', 'gml', 'dot', 'leda'"
                    " [Default: 'graphml']"))
@click.option("--convert2folder/--dont_convert2folder", default=True, 
              help=("Should phuego organize result files into a folder structure?"
                    " [Default: --convert2folder]"))
@click.option("--include_isolated_egos_in_kde_net", "-ie", is_flag=True, 
              help=("Should we include isolated nodes in the output network?"
                    " [Flag option. If unused, default is False]")) 
def main(support_folder, result_folder, input_file, test_path, layer_division, 
         layer_def_path, ini_path, damping_seed, rwr_threshold, 
         use_existing_rwr, semsim, damping_ego, kde_cutoff, damping_module, 
         fisher_geneset, fisher_threshold, fisher_background, net_format, 
         convert2folder, include_isolated_egos_in_kde_net):
    """
    Run phuEGO with user input.
    """
    if test_path:
        if input_file:
            raise click.UsageError("Use only one of --input_file/-i and the deprecated --test_path/-tpath.")
        click.echo("WARNING: --test_path/-tpath is deprecated, use --input_file/-i instead.", err=True)
        input_file = test_path
    if not input_file:
        raise click.UsageError("Missing option '--input_file' / '-i'.")
    print("Run phuEGO with user input dataset")

    # Create ini_pos and ini_neg, by default or by reading the ini_path file. 
    if(ini_path == ""):
       ini_pos = ["False"]
       ini_neg = ["False"]
    else:
       f1=open(ini_path)
       ini_pos = f1.readline().strip()
       ini_pos = ini_pos.split(",")
       ini_neg = f1.readline().strip()
       ini_neg = ini_neg.split(",")

    # Assert if the layer_division and the layer_def_path is provided properly. 
    # Including checking if the file exist (can be accessed).
    phuego(
        support_data_folder=support_folder,
        res_folder=result_folder,
        input_file=input_file,
        fisher_geneset=fisher_geneset,
        fisher_threshold=fisher_threshold,
        fisher_background=fisher_background,
        layer_division=layer_division,
        layer_definition_path=layer_def_path,
        ini_pos=ini_pos,
        ini_neg=ini_neg,
        damping_seed_propagation=damping_seed,
        damping_ego_decomposition=damping_ego,
        damping_module_detection=damping_module,
        rwr_threshold=rwr_threshold,
        semsim=semsim,
        kde_cutoff=kde_cutoff,
        use_existing_rwr=use_existing_rwr,
        convert2folder=convert2folder,
        include_isolated_egos_in_KDE_net=include_isolated_egos_in_kde_net,
        net_format=net_format,
        )



if __name__ == '__main__':
    cli()