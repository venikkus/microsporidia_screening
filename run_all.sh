#!/bin/bash
DEFAULT_BUSCO_LIB="eukaryota_odb12"

declare -a configs=(
    "GCA_005281655.1 TAMU_Nfulva_1.0" # Nylanderia fulva v0
    # "GCF_005281655.2 TAMU_Nfulva_1.1" # Nylanderia fulva v1
    "GCF_000190715.1 v1.0" # Dictyostelium purpureum

    # from PARAMAG
    "GCA_001875675.1 ASM187567v1" # Amphiamblys sp. WSBS2006"
    "GCF_000203795.2 v1.1" # Batrachochytrium dendrobatidis JAM81" # replaced by v2 as contaminated sample
    "GCA_002102555.1 Catan2" # Catenaria anguillulae PL171"
    "GCA_002705745.1 Coere1" # Coemansia reversa NRRL 1564"
    "GCA_001566745.1 NRRL28638" # Conidiobolus coronatus NRRL 28638"
    "GCA_014805705.1 ASM1480570v1" # Cucumispora dikerogammari"
    "GCA_016256075.1 ASM1625607v1" # Dictyocoela muelleri"
    "GCA_002081675.1 ASM208167v1" # Ecytonucleospora hepatopenaei"
    "GCA_002087915.1 ASM208791v1" # Enterospora canceri"
    "GCA_002087885.1 ASM208788v1" # Hepatospora eriocheir"
    "GCF_000143565.1 V1.0" # Laccaria bicolor S238N-H82"
    "GCA_008728235.1 ASM872823v1" # Lichtheimia ramosa"
    "GCA_003600395.1 ASM360039v1" # Metchnikovella incurvata"
    "GCF_000760515.2 UGP1.1" # Mitosporidium daphniae"
    "GCA_000240685.2 ASM24068v2" # Mortierella alpina ATCC 32222"
    "GCA_001642395.1 ASM164239v1" # Nematocida displodere" # GCF exist
    "GCA_002794465.1 KSL3_v6" # Paramicrosporidium saccamoebae"
    "GCA_001432165.1 ASM143216v1" # Pseudoloma neurophilia
    "GCF_000149925.1 ASM14992v1" # Puccinia graminis f. sp. tritici CRL 75-36-700-3
    "GCA_000697195.1 MucRam97-1192-1.0" # Rhizopus arrhizus
    "GCA_000442015.1 Rozella_k41_t100" # Rozella allomycis CSF55
    "GCF_000146045.2 R64" # Saccharomyces cerevisiae S288C
    "GCF_000002945.1 ASM294v3" # Schizosaccharomyces pombe (fission yeast)
    "GCF_000182565.1 ASM187567v1" # Spizellomyces punctatus
    "GCA_000316135.1 ASM31613v1" # Trachipleistophora hominis"
    "GCA_004000155.1 ASM400015v1" # Tubulinosema ratisbonensis"

    # UNICONTA
    # opistoconta

    # holozoa
    "GCF_000151315.2 C_owczarzaki_V2" # Capsaspora owczarzaki ATCC 30864"
    "GCF_000002865.3 V1.0" # Monosiga brevicollis MX1"
    "GCF_000188695.1 Proterospongia_sp_ATCC50818" # Salpingoeca rosetta"

    # aphelida
    "GCA_036784855.1 ZIN_Aphins_1.0" # Aphelidium insulamus"

    # BIKONTA
    # SAR
    # alveolata
    # gregarina
    "GCF_000223845.1 GNI3" # Gregarina niphandrodes
    "GCF_000006515.1 JCVI-cmg-v1.0" # Cryptosporidium muris RN66
    # coccidia
    "GCF_000499605.1 EMW001" # Eimeria maxima
    "GCF_000208865.1 ASM20886v2" # Neospora caninum Liverpool
    "GCA_000727475.1 ASM72747v1" # Sarcocystis neurona
    "GCF_000006565.2 TGA4" # Toxoplasma gondii ME49

    # Stramenopiles
    # Oomycota
    "GCF_004359215.1 BlacSF5v2" # Bremia lactucae
    "GCF_000142945.1 ASM14294v1" # Phytophthora infestans T30-4

    # rhisaria
    # Plasmodiophoridae
    "GCA_036867785.1 ULAVAL_Pb3A" # Plasmodiophora brassicae
    "GCA_049724395.1 NDSU-SsMN2022" # Spongospora subterranea f. sp. subterranea
    "GCA_003693705.1 ASM369370v1" # Polymyxa betae
    # haplosporidia
    "GCA_025330925.1 Haplo_1"

    # Excavata
    # Metamonada
    "GCF_001839685.1 ASM183968v2" # Tritrichomonas foetus
    "GCF_026262505.1 NYU_TvagG3_2" # Trichomonas vaginalis G3
    # discoba
    "GCF_000227135.1 ASM22713v2" # Leishmania donovani
    "GCF_000002445.2 ASM244v1" # Trypanosoma brucei brucei TREU927
    "GCF_008403515.1 ASM840351v1" # Naegleria fowleri

    # UNICONTA
    # holomycota, nuclearidis
    # nuclearia
    "GCA_943704415.1 Parvularia_atlantis_v1" # Parvularia atlantis"
    # fonticulidis
    "GCF_000388065.1 Font_alba_ATCC_38817_V2" # Fonticula alba"

    # Amoebozoa
    "GCF_000208925.1 JCVI-ESG2-1.0" # Entamoeba histolytica HM-1:IMSS
    "GCA_003640415.1 KYO_Dpur_P1Ba_4" # Dictyostelium purpureum"
    "GCF_000313135.1 Acastellanii.strNEFF v1" # Acanthamoeba castellanii str. Neff"
    "GCF_000004695.1 dicty_2.7" # Dictyostelium discoideum AX4"
)

for entry in "${configs[@]}"; do
    set -- $entry
    id=$1
    assembly=$2
    busco_lib=${3:-$DEFAULT_BUSCO_LIB}
    echo ">>> Running Snakemake for $id ($assembly)"
    snakemake --cores 30 --use-conda --rerun-incomplete --config id=$id assembly=$assembly
done