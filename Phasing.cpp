#include "Phasing.h"
#include "PhasingProcess.h"
#include "Util.h"
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <getopt.h>
#include <unistd.h>
#include <limits>


#define SUBPROGRAM "phase"

static const char *CORRECT_USAGE_MESSAGE =
"Usage: "  " " SUBPROGRAM " [OPTION] ... READSFILE\n"
"   --help                                 display this help and exit.\n\n"
"require arguments:\n"
"   -s, --snp-file=NAME                    input SNP vcf file, or a VCF file with both SNPs and indels.\n"
"   -b, --bam-file=NAME                    input bam file.\n"
"   -r, --reference=NAME                   reference fasta.\n"
"   -c, --caller=NAME                      variant caller name.\n"
"                                          options: clairs_to_ss, clairs_to_ssrs, deepsomatic_to\n\n"

"optional arguments:\n"
"   --sv-file=NAME                         input SV vcf file.\n"
"   --mod-file=NAME                        input modified vcf file.(produce by longphase modcall)\n"
"   -t, --threads=Num                      number of thread. default:1\n"
"   -o, --out-prefix=NAME                  prefix of phasing result. default: result\n"
"   --indels                               phase small indel. default: False\n"
"   --dot                                  each contig/chromosome will generate dot file.\n"
"   --loh                                  output LOH results. default: False\n\n"

"somatic arguments:\n"
"   --purity=[0~1]                         set sample purity directly (PURPLE is then skipped unless --purple-output-dir is given);\n"
"                                          if omitted, use the PURPLE estimate (tumor DNA fraction), or the built-in estimate\n"
"                                          with --disable-purple or when PURPLE cannot run.\n"
"   --disable-calling                      disable longphase calling mode. default: False\n"
"   --disable-pon-tag                      disable reading the VCF FILTER field PON to determine germline variants. default: False\n"
"   --disable-refine-somatic               do not modify VCF FILTER based on somatic refinement. default: False\n"
"   --pon-file=NAME                        input PON VCF file. determines germline variants using position-based matching.\n"
"                                          input format: A.vcf,B.vcf\n"
"   --strict-pon-file=NAME                 input PON VCF file. determines germline variants using both position and ALT allele matching.\n"
"                                          input format: A.vcf,B.vcf\n"
"   --somaticConnectAdjacent=Num           connect adjacent N SNPs. default:6\n\n"

"methylation XGBoost somatic refinement arguments:\n"
"   --methyl-xgb                           enable the optional methylation-based somatic refinement filter.\n"
"                                          requires a single tumor or tumor-mixture BAM with valid MM/ML tags.\n"
"                                          applied only when the supplied or estimated purity is <=0.7. default: False\n"
"   --methyl-xgb-snv-threshold=[0~1]       SNV somatic probability threshold. default:0.44\n"
"   --methyl-xgb-indel-threshold=[0~1]     indel somatic probability threshold. default:0.19\n"
"   --methyl-window=Num                    variant-centered methylation window radius. default:2000\n"
"   --meth-high=[0~1]                      high methylation probability threshold. default:0.8\n"
"   --meth-low=[0~1]                       low methylation probability threshold. default:0.2\n\n"

"PURPLE tumor purity arguments (PURPLE runs by default with the GRCh38 HMF resource files bundled in resources/):\n"
"   --disable-purple                       use the built-in tumor purity estimate instead of PURPLE.\n"
"   --hmf-resource-dir=DIR                 directory of the HMF resource files. default: resources/ next to the longphase-to binary,\n"
"                                          or ../share/longphase-to/resources relative to it\n"
"                                          giving any AMBER/COBALT file option below replaces the bundled set,\n"
"                                          so all required AMBER and COBALT files must then be given.\n"
"   --amber-loci=NAME                      AmberGermlineSites.38.tsv.gz. enables the AMBER consumer on the shared BAM scan.\n"
"   --amber-excluded-bed=NAME              tumorOnlyExcludedSnp.38.bed. required together with --amber-loci.\n"
"   --amber-output-dir=DIR                 write <sample>.amber.baf.tsv.gz, .amber.qc and .amber.baf.pcf into DIR.\n"
"   --amber-sample=NAME                    sample id used for the AMBER output file names.\n"
"   --amber-min-base-quality=Num           AMBER base quality threshold. default:13\n"
"   --amber-min-map-quality=Num            AMBER mapping quality threshold. default:50\n"
"   --cobalt-gc-profile=NAME               GC_profile.1000bp.38.cnp. enables the COBALT consumer.\n"
"   --cobalt-excluded-regions=NAME         excluded regions tsv. required together with --cobalt-gc-profile.\n"
"   --cobalt-diploid-bed=NAME              tumor-only diploid bed.gz. optional.\n"
"   --cobalt-output-dir=DIR                write <sample>.cobalt.ratio.tsv.gz, .cobalt.ratio.pcf and .cobalt.gc.median.tsv.\n"
"   --cobalt-sample=NAME                   sample id used for the COBALT output file names.\n"
"   --cobalt-min-map-quality=Num           COBALT mapping quality threshold. default:10\n"
"   --ensembl_data_dir=DIR                 Ensembl data cache for PURPLE. optional: used only for the DeletedGenes QC count.\n"
"   --purple-output-dir=DIR                write the six PURPLE core outputs.\n"
"   --purple-sample=NAME                   sample id used for the PURPLE output file names. default: --amber-sample\n"
"   --disable-purple-loh-fill              do not fill AMBER BAF observations in longphase-to LOH segments before PURPLE fitting.\n"
"                                          (the fill is on by default; it writes <sample>.purple.loh_fill.tsv)\n"
"   --purple-loh-fill-min-coverage=Num     minimum fraction of a segment covered by longphase-to LOH for the fill. default:0.8\n"
"   --purple-cpdump-dir=DIR                write PURPLE checkpoint dumps (CP-P*) into DIR.\n"
"   --disable-purple-phased-baf            use the per-site folded median for the BAF of fitting regions instead of the\n"
"                                          haplotype-orientation HMM over the first-round phased SNVs (the HMM is on by default).\n"
"   --disable-purple-exclude-allosomes     tumor-only: fit purity on X too (PURPLE 4.4 behaviour). by default X and Y are\n"
"                                          excluded from purity fitting (PURPLE 4.0-4.3 behaviour).\n"
"   --disable-purple-loh-tdf-window        do not restrict PURPLE candidates to the tumor DNA fraction of LOH segments\n"
"                                          (on by default with the phased BAF; it writes <sample>.purple.loh_tdf.tsv).\n"
"   --disable-purple-scale-correction      do not refit at about twice the selected ploidy when the segment copy numbers sit on\n"
"                                          the integer lattice of twice the ploidy (ploidy >= 2, within the LOH TDF window).\n"
"                                          (on by default; it writes <sample>.purple.scale_check.tsv).\n\n"

"parse alignment arguments:\n"
"   -q, --mappingQuality=Num               filter alignment if mapping quality is lower than threshold. default:1\n"
"   -x, --mismatchRate=Num                 mark reads as false if mismatchRate of them are higher than threshold. default:3\n\n"

"phasing graph arguments:\n"
"   -p, --baseQuality=[0~90]               change edge's weight to --edgeWeight if base quality is lower than the threshold. default:12\n"
"   -e, --edgeWeight=[0~1]                 if one of the bases connected by the edge has a quality lower than --baseQuality\n"
"                                          its weight is reduced from the normal 1. default:0.1\n"
"   -a, --connectAdjacent=Num              connect adjacent N SNPs. default:35\n"
"   -d, --distance=Num                     phasing two variant if distance less than threshold. default:300000\n"
"   -1, --edgeThreshold=[0~1]              give up SNP-SNP phasing pair if the number of reads of the \n"
"                                          two combinations are similar. default:0.7\n"
"   -L, --overlapThreshold=[0~1]           filtering different alignments of the same read if there is overlap. default:0.2 \n\n"


"haplotag read correction arguments:\n"
"   -m, --readConfidence=[0.5~1]           The confidence of a read being assigned to any haplotype. default:0.65\n"
"   -n, --snpConfidence=[0.5~1]            The confidence of assigning two alleles of a SNP to different haplotypes. default:0.75\n\n";

static const char* shortopts = "s:b:o:t:r:d:1:a:q:x:p:e:n:m:L:c:";

enum { OPT_HELP = 1 , DOT_FILE, SV_FILE, MOD_FILE, IS_ONT, IS_PB, PHASE_INDEL, VERSION, PON_FILE, STRICT_PON_FILE, SOMATIC_CONNECT_ADJACENT, OUTPUT_LOH, OUTPUT_SGE, OUTPUT_LGE, OUTPUT_GE, DISABLE_PON_TAG, DISABLE_CALLING, DISABLE_REFINE_SOMATIC, OPT_PURITY, METHYL_XGB, DISABLE_METHYL_XGB, METHYL_XGB_SNV_THRESHOLD, METHYL_XGB_INDEL_THRESHOLD, METHYL_WINDOW, METH_HIGH, METH_LOW,
       AMBER_LOCI, AMBER_EXCLUDED_BED, AMBER_OUTPUT_DIR, AMBER_SAMPLE,
       AMBER_MIN_BASE_QUALITY, AMBER_MIN_MAP_QUALITY, AMBER_CPDUMP_DIR,
       COBALT_GC_PROFILE, COBALT_DIPLOID_BED, COBALT_EXCLUDED_REGIONS,
       PURPLE_ENSEMBL_DATA_DIR, PURPLE_OUTPUT_DIR, PURPLE_SAMPLE,
       COBALT_OUTPUT_DIR, COBALT_SAMPLE, COBALT_MIN_MAP_QUALITY,
       DISABLE_PURPLE_LOH_FILL, PURPLE_CPDUMP_DIR, DISABLE_PURPLE_PHASED_BAF, DISABLE_PURPLE_EXCLUDE_ALLOSOMES,
       DISABLE_PURPLE_LOH_TDF_WINDOW, DISABLE_PURPLE_SCALE_CORRECTION,
       DISABLE_PURPLE = 124, HMF_RESOURCE_DIR = 125,
       PURPLE_LOH_FILL_MIN_COVERAGE = 126};  // '~': the next enum value would be '1' (49), a short option; getopt_long's result is stored in a char, so it must stay <= 127

static const struct option longopts[] = {
    { "help",                 no_argument,        NULL, OPT_HELP },
    { "dot",                  no_argument,        NULL, DOT_FILE },  
    { "ont",                  no_argument,        NULL, IS_ONT }, 
    { "pb",                   no_argument,        NULL, IS_PB }, 
    { "version",              no_argument,        NULL, VERSION }, 
    { "indels",               no_argument,        NULL, PHASE_INDEL },   
    { "loh",                  no_argument,        NULL, OUTPUT_LOH },
    { "sge",                  no_argument,        NULL, OUTPUT_SGE },
    { "lge",                  no_argument,        NULL, OUTPUT_LGE },
    { "ge",                   no_argument,        NULL, OUTPUT_GE },
    { "sv-file",              required_argument,  NULL, SV_FILE },  
    { "mod-file",             required_argument,  NULL, MOD_FILE },
    { "pon-file",             required_argument,  NULL, PON_FILE },
    { "strict-pon-file",      required_argument,  NULL, STRICT_PON_FILE },
    { "somaticConnectAdjacent", required_argument,  NULL, SOMATIC_CONNECT_ADJACENT },
    { "disable-pon-tag",      no_argument,        NULL, DISABLE_PON_TAG },
    { "disable-calling",      no_argument,        NULL, DISABLE_CALLING },
    { "disable-refine-somatic", no_argument,        NULL, DISABLE_REFINE_SOMATIC },
    { "methyl-xgb",           no_argument,        NULL, METHYL_XGB },
    { "disable-methyl-xgb",   no_argument,        NULL, DISABLE_METHYL_XGB },
    { "methyl-xgb-snv-threshold", required_argument,  NULL, METHYL_XGB_SNV_THRESHOLD },
    { "methyl-xgb-indel-threshold", required_argument,  NULL, METHYL_XGB_INDEL_THRESHOLD },
    { "methyl-window",        required_argument,  NULL, METHYL_WINDOW },
    { "meth-high",            required_argument,  NULL, METH_HIGH },
    { "meth-low",             required_argument,  NULL, METH_LOW },
    { "reference",            required_argument,  NULL, 'r' },
    { "snp-file",             required_argument,  NULL, 's' },
    { "bam-file",             required_argument,  NULL, 'b' },
    { "out-prefix",           required_argument,  NULL, 'o' },
    { "threads",              required_argument,  NULL, 't' },
    { "distance",             required_argument,  NULL, 'd' },
    { "edgeThreshold",        required_argument,  NULL, '1' },
    { "connectAdjacent",      required_argument,  NULL, 'a' },
    { "mappingQuality",       required_argument,  NULL, 'q' },
    { "mismatchRate",       required_argument,  NULL, 'x' },
    { "baseQuality",       required_argument,  NULL, 'p' },
    { "edgeWeight",       required_argument,  NULL, 'e' },
    { "snpConfidence",        required_argument,  NULL, 'n' },
    { "readConfidence",       required_argument,  NULL, 'm' },
    { "overlapThreshold",     required_argument,  NULL, 'L' },
    { "caller",               required_argument,  NULL, 'c' },
    { "purity",               required_argument,  NULL, OPT_PURITY },
    { "amber-loci",           required_argument,  NULL, AMBER_LOCI },
    { "amber-excluded-bed",   required_argument,  NULL, AMBER_EXCLUDED_BED },
    { "amber-output-dir",     required_argument,  NULL, AMBER_OUTPUT_DIR },
    { "amber-sample",         required_argument,  NULL, AMBER_SAMPLE },
    { "amber-min-base-quality", required_argument, NULL, AMBER_MIN_BASE_QUALITY },
    { "amber-min-map-quality",  required_argument, NULL, AMBER_MIN_MAP_QUALITY },
    { "amber-cpdump-dir",     required_argument,  NULL, AMBER_CPDUMP_DIR },
    { "cobalt-gc-profile",    required_argument,  NULL, COBALT_GC_PROFILE },
    { "cobalt-diploid-bed",   required_argument,  NULL, COBALT_DIPLOID_BED },
    { "cobalt-excluded-regions", required_argument, NULL, COBALT_EXCLUDED_REGIONS },
    { "ensembl_data_dir",     required_argument,  NULL, PURPLE_ENSEMBL_DATA_DIR },
    { "purple-output-dir",    required_argument,  NULL, PURPLE_OUTPUT_DIR },
    { "purple-sample",        required_argument,  NULL, PURPLE_SAMPLE },
    { "cobalt-output-dir",    required_argument,  NULL, COBALT_OUTPUT_DIR },
    { "cobalt-sample",        required_argument,  NULL, COBALT_SAMPLE },
    { "cobalt-min-map-quality", required_argument, NULL, COBALT_MIN_MAP_QUALITY },
    { "disable-purple-loh-fill", no_argument,     NULL, DISABLE_PURPLE_LOH_FILL },
    { "purple-loh-fill-min-coverage", required_argument, NULL, PURPLE_LOH_FILL_MIN_COVERAGE },
    { "purple-cpdump-dir",    required_argument,  NULL, PURPLE_CPDUMP_DIR },
    { "disable-purple-phased-baf", no_argument,   NULL, DISABLE_PURPLE_PHASED_BAF },
    { "disable-purple-exclude-allosomes", no_argument, NULL, DISABLE_PURPLE_EXCLUDE_ALLOSOMES },
    { "disable-purple-loh-tdf-window", no_argument, NULL, DISABLE_PURPLE_LOH_TDF_WINDOW },
    { "disable-purple-scale-correction", no_argument, NULL, DISABLE_PURPLE_SCALE_CORRECTION },
    { "disable-purple",       no_argument,        NULL, DISABLE_PURPLE },
    { "hmf-resource-dir",     required_argument,  NULL, HMF_RESOURCE_DIR },
    { NULL, 0, NULL, 0 }
};

namespace {
bool hasOnlyTrailingWhitespace(const char *text) {
    while(text != nullptr && *text != '\0') {
        if(!std::isspace(static_cast<unsigned char>(*text))) {
            return false;
        }
        text++;
    }
    return true;
}

bool parseFiniteDouble(const char *text, double &value) {
    if(text == nullptr || *text == '\0') {
        return false;
    }

    errno = 0;
    char *end = nullptr;
    const double parsed = std::strtod(text, &end);
    if(end == text || errno == ERANGE || !hasOnlyTrailingWhitespace(end) || !std::isfinite(parsed)) {
        return false;
    }

    value = parsed;
    return true;
}

bool parseFiniteFloat(const char *text, float &value) {
    double parsed = 0.0;
    if(!parseFiniteDouble(text, parsed) ||
       parsed < -std::numeric_limits<float>::max() ||
       parsed > std::numeric_limits<float>::max()) {
        return false;
    }

    const float converted = static_cast<float>(parsed);
    if(!std::isfinite(converted)) {
        return false;
    }

    value = converted;
    return true;
}

bool parseInteger(const char *text, int &value) {
    if(text == nullptr || *text == '\0') {
        return false;
    }

    errno = 0;
    char *end = nullptr;
    const long parsed = std::strtol(text, &end, 10);
    if(end == text || errno == ERANGE || !hasOnlyTrailingWhitespace(end) ||
       parsed < std::numeric_limits<int>::min() ||
       parsed > std::numeric_limits<int>::max()) {
        return false;
    }

    value = static_cast<int>(parsed);
    return true;
}

const char *numericOptionValue(const char *text) {
    return text == nullptr ? "" : text;
}
}

namespace opt
{
    static int numThreads = 1;
    static int distance = 300000;
    static std::string snpFile="";
    static std::string svFile="";
    static std::string modFile="";
    static std::string ponFile="";
    static std::string strictPonFile="";
    static std::vector<std::string> bamFile;
    static std::string fastaFile="";
    static std::string resultPrefix="result";
    static std::string callerStr="";
    static Caller caller = CALLER_UNDEFINED;
    static bool generateDot=false;
    static bool phaseIndel=false;
    static bool disablePonTag=false;
    static bool disableCalling=false;
    static bool disableRefineSomatic=false;
    static bool enableMethylXgb=false;
    static bool methylXgbExplicitEnable=false;
    static bool methylXgbExplicitDisable=false;
    static bool methylXgbTuningSet=false;
    static double methylXgbSnvThreshold=METHYL_XGB_DEFAULT_SNV_THRESHOLD;
    static double methylXgbIndelThreshold=METHYL_XGB_DEFAULT_INDEL_THRESHOLD;
    static int methylXgbWindow=2000;
    static float methylXgbMethHigh=0.8f;
    static float methylXgbMethLow=0.2f;
    
    static int connectAdjacent = 35;
    static int mappingQuality = 1;
    static double mismatchRate = 3;
    
    static int baseQuality = 12;
    static double edgeWeight = 0.1 ;
    
    static double snpConfidence  = 0.75;
    static double readConfidence = 0.65;
    
    static double edgeThreshold = 0.7;

    static double overlapThreshold = 0.2;

    static std::string command;

    static int somaticConnectAdjacent = 6;

    // ---- AMBER 整合 ----
    static std::string amberLoci="";
    static std::string amberExcludedBed="";
    static std::string amberOutputDir="";
    static std::string amberSample="";
    static int amberMinBaseQuality=13;
    static int amberMinMapQuality=50;
    static std::string amberCpDumpDir="";

    // ---- COBALT 整合 ----
    static std::string cobaltGcProfile="";
    static std::string cobaltDiploidBed="";
    static std::string cobaltExcludedRegions="";
    static std::string cobaltOutputDir="";
    static std::string cobaltSample="";
    static int cobaltMinMapQuality=10;

    // ---- PURPLE 整合 ----
    // 刻意沒有 ref_genome：染色體長度取自 BAM header @SQ，見 PhasingProcess.h 的說明。
    static std::string purpleEnsemblDataDir="";
    static std::string purpleOutputDir="";
    static std::string purpleSample="";
    static bool purpleLohFill=true;
    static double purpleLohFillMinCoverage=0.8;
    static std::string purpleCpDumpDir="";
    static bool purplePhasedBaf=true;
    static bool purpleExcludeAllosomes=true;
    static bool purpleLohTdfWindow=true;
    static bool purpleScaleCorrection=true;
    static bool disablePurple=false;
    static std::string hmfResourceDir="";

    static bool outputLOH = false;
    static bool outputSGE = false;
    static bool outputLGE = false;
    static bool outputGE = false;
    static double purity = -1.0; // user-provided purity; negative means unset
}

// 依序找：執行檔旁的 resources/（release 壓縮檔、repo 根目錄），
// 以及 <執行檔目錄>/../share/longphase-to/resources（Docker 映像安裝到 /usr/local 的配置）。
// 都沒有時回傳第一個，呼叫端會因缺檔而警告並改用內建 purity 估計。
static std::string defaultHmfResourceDir()
{
    char path[4096];
    const ssize_t length = readlink("/proc/self/exe", path, sizeof(path) - 1);
    if(length <= 0){
        return "resources";
    }
    path[length] = '\0';
    std::string exe(path);
    const std::size_t slash = exe.find_last_of('/');
    const std::string exeDir = slash == std::string::npos ? std::string(".") : exe.substr(0, slash);
    const std::string candidates[] = {exeDir + "/resources", exeDir + "/../share/longphase-to/resources"};
    for(const std::string &dir : candidates){
        std::ifstream probe((dir + "/AmberGermlineSites.38.tsv.gz").c_str());
        if(probe.is_open()){
            return dir;
        }
    }
    return candidates[0];
}

void PhasingOptions(int argc, char** argv)
{
    optind=1;    //reset getopt

    bool die = false;
    for (char c; (c = getopt_long(argc, argv, shortopts, longopts, NULL)) != -1;)
    {
        std::istringstream arg(optarg != NULL ? optarg : "");
        switch (c)
        {
        case 's': arg >> opt::snpFile; break;
        case 't': arg >> opt::numThreads; break;
        case 'o': arg >> opt::resultPrefix; break;
        case 'r': arg >> opt::fastaFile; break;  
        case 'd': arg >> opt::distance; break;  
        case '1': arg >> opt::edgeThreshold; break; 
        case 'a': arg >> opt::connectAdjacent; break;
        case 'q': arg >> opt::mappingQuality; break;
        case 'x': arg >> opt::mismatchRate; break;
        case 'p': arg >> opt::baseQuality; break;
        case 'e': arg >> opt::edgeWeight; break;
        case 'n': arg >> opt::snpConfidence; break;
        case 'm': arg >> opt::readConfidence; break;
        case 'L': arg >> opt::overlapThreshold; break;
        case 'c': arg >> opt::callerStr; break;
        case 'b': {
            std::string bamFile;
            arg >> bamFile;
            opt::bamFile.push_back(bamFile); break;
        }
        case SV_FILE:  arg >> opt::svFile; break; 
        case MOD_FILE: arg >> opt::modFile; break; 
        case PHASE_INDEL: opt::phaseIndel=true; break; 
        case DOT_FILE: opt::generateDot=true; break;
        case PON_FILE: arg >> opt::ponFile; break;
        case STRICT_PON_FILE: arg >> opt::strictPonFile; break;
        case SOMATIC_CONNECT_ADJACENT: arg >> opt::somaticConnectAdjacent; break;
        case OUTPUT_LOH: opt::outputLOH=true; break;
        case OUTPUT_SGE: opt::outputSGE=true; break;
        case OUTPUT_LGE: opt::outputLGE=true; break;
        case OUTPUT_GE: opt::outputGE=true; break;
        case DISABLE_PON_TAG: opt::disablePonTag=true; break;
        case DISABLE_CALLING: opt::disableCalling=true; break;
        case DISABLE_REFINE_SOMATIC: opt::disableRefineSomatic=true; break;
        case OPT_PURITY:
            if(!parseFiniteDouble(optarg, opt::purity) || opt::purity < 0.0 || opt::purity > 1.0) {
                std::cerr << SUBPROGRAM " invalid purity. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --purity=[0~1]\n";
                die = true;
            }
            break;
        case METHYL_XGB: opt::enableMethylXgb=true; opt::methylXgbExplicitEnable=true; break;
        case DISABLE_METHYL_XGB: opt::enableMethylXgb=false; opt::methylXgbExplicitDisable=true; break;
        case METHYL_XGB_SNV_THRESHOLD:
            opt::methylXgbTuningSet=true;
            if(!parseFiniteDouble(optarg, opt::methylXgbSnvThreshold)) {
                std::cerr << SUBPROGRAM " invalid methyl-xgb-snv-threshold. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --methyl-xgb-snv-threshold=[0~1]\n";
                die = true;
            }
            break;
        case METHYL_XGB_INDEL_THRESHOLD:
            opt::methylXgbTuningSet=true;
            if(!parseFiniteDouble(optarg, opt::methylXgbIndelThreshold)) {
                std::cerr << SUBPROGRAM " invalid methyl-xgb-indel-threshold. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --methyl-xgb-indel-threshold=[0~1]\n";
                die = true;
            }
            break;
        case METHYL_WINDOW:
            opt::methylXgbTuningSet=true;
            if(!parseInteger(optarg, opt::methylXgbWindow)) {
                std::cerr << SUBPROGRAM " invalid methyl-window. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --methyl-window=Num\n";
                die = true;
            }
            break;
        case METH_HIGH:
            opt::methylXgbTuningSet=true;
            if(!parseFiniteFloat(optarg, opt::methylXgbMethHigh)) {
                std::cerr << SUBPROGRAM " invalid meth-high. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --meth-high=[0~1]\n";
                die = true;
            }
            break;
        case METH_LOW:
            opt::methylXgbTuningSet=true;
            if(!parseFiniteFloat(optarg, opt::methylXgbMethLow)) {
                std::cerr << SUBPROGRAM " invalid meth-low. value: "
                          << numericOptionValue(optarg)
                          << "\n please check --meth-low=[0~1]\n";
                die = true;
            }
            break;
        case AMBER_LOCI: arg >> opt::amberLoci; break;
        case AMBER_EXCLUDED_BED: arg >> opt::amberExcludedBed; break;
        case AMBER_OUTPUT_DIR: arg >> opt::amberOutputDir; break;
        case AMBER_SAMPLE: arg >> opt::amberSample; break;
        case AMBER_MIN_BASE_QUALITY: arg >> opt::amberMinBaseQuality; break;
        case AMBER_MIN_MAP_QUALITY: arg >> opt::amberMinMapQuality; break;
        case AMBER_CPDUMP_DIR: arg >> opt::amberCpDumpDir; break;
        case COBALT_GC_PROFILE: arg >> opt::cobaltGcProfile; break;
        case COBALT_DIPLOID_BED: arg >> opt::cobaltDiploidBed; break;
        case COBALT_EXCLUDED_REGIONS: arg >> opt::cobaltExcludedRegions; break;
        case PURPLE_ENSEMBL_DATA_DIR: arg >> opt::purpleEnsemblDataDir; break;
        case PURPLE_OUTPUT_DIR: arg >> opt::purpleOutputDir; break;
        case PURPLE_SAMPLE: arg >> opt::purpleSample; break;
        case DISABLE_PURPLE_LOH_FILL: opt::purpleLohFill=false; break;
        case PURPLE_LOH_FILL_MIN_COVERAGE: arg >> opt::purpleLohFillMinCoverage; break;
        case PURPLE_CPDUMP_DIR: arg >> opt::purpleCpDumpDir; break;
        case DISABLE_PURPLE_PHASED_BAF: opt::purplePhasedBaf=false; break;
        case DISABLE_PURPLE_EXCLUDE_ALLOSOMES: opt::purpleExcludeAllosomes=false; break;
        case DISABLE_PURPLE_LOH_TDF_WINDOW: opt::purpleLohTdfWindow=false; break;
        case DISABLE_PURPLE_SCALE_CORRECTION: opt::purpleScaleCorrection=false; break;
        case DISABLE_PURPLE: opt::disablePurple=true; break;
        case HMF_RESOURCE_DIR: arg >> opt::hmfResourceDir; break;
        case COBALT_OUTPUT_DIR: arg >> opt::cobaltOutputDir; break;
        case COBALT_SAMPLE: arg >> opt::cobaltSample; break;
        case COBALT_MIN_MAP_QUALITY: arg >> opt::cobaltMinMapQuality; break;
        case OPT_HELP:
            std::cout << CORRECT_USAGE_MESSAGE;
            exit(EXIT_SUCCESS);
        }
    }
    
    for(int i = 0; i < argc; ++i){
        opt::command.append(argv[i]);
        opt::command.append(" ");
    }

    if (argc - optind < 0 )
    {
        std::cerr << SUBPROGRAM ": missing arguments\n";
        die = true;
    }
    
    if( opt::snpFile != "")
    {
        std::ifstream openFile( opt::snpFile.c_str() );
        if( !openFile.is_open() )
        {
            std::cerr<< "File " << opt::snpFile << " not exist.\n\n";
            die = true;
        }
    }
    else{
        std::cerr << SUBPROGRAM ": missing SNP file.\n";
        die = true;
    }
    
    if( opt::fastaFile != "")
    {
        std::ifstream openFile( opt::fastaFile.c_str() );
        if( !openFile.is_open() )
        {
            std::cerr<< "File " << opt::fastaFile << " not exist.\n\n";
            die = true;
        }
    }
    else{
        std::cerr << SUBPROGRAM ": missing reference.\n";
        die = true;
    }

    if(opt::bamFile.empty()){
        std::cerr << SUBPROGRAM ": missing BAM file.\n";
        die = true;
    }

    // ---- 內建 HMF 參考檔 ----
    // 預設以 PURPLE 估 purity，只需要使用者原本就給的 -s／-b／-r。使用者沒有自行指定任何
    // AMBER／COBALT 檔案時，從 --hmf-resource-dir（預設為執行檔旁的 resources/）補上全套；
    // 自行指定了任何一個，就完全照使用者給的（下方的「全給或全不給」檢查照舊）。
    // 預設目錄缺檔時只警告並改用內建估計；明確給了 --hmf-resource-dir 卻缺檔則是輸入錯誤。
    // 給了 --purity 時 PURPLE 的估計用不到，預設不跑；同時給了 --purple-output-dir 表示要 PURPLE 的輸出檔，照跑。
    const bool purityGiven = opt::purity >= 0.0;
    if(!opt::disablePurple && (!purityGiven || !opt::purpleOutputDir.empty())
       && opt::amberLoci.empty() && opt::amberExcludedBed.empty()
       && opt::cobaltGcProfile.empty() && opt::cobaltExcludedRegions.empty()){
        const bool explicitDir = !opt::hmfResourceDir.empty();
        const std::string dir = explicitDir ? opt::hmfResourceDir : defaultHmfResourceDir();
        const std::string amberLoci = dir + "/AmberGermlineSites.38.tsv.gz";
        const std::string amberExcludedBed = dir + "/tumorOnlyExcludedSnp.38.bed";
        const std::string cobaltGcProfile = dir + "/GC_profile.1000bp.38.cnp.gz";
        const std::string cobaltExcludedRegions = dir + "/excluded_regions.38.tsv";
        const std::string cobaltDiploidBed = dir + "/DiploidRegions.38.bed.gz";
        std::vector<std::string> missing;
        for(const std::string &path : {amberLoci, amberExcludedBed, cobaltGcProfile, cobaltExcludedRegions, cobaltDiploidBed}){
            std::ifstream openFile(path.c_str());
            if(!openFile.is_open()){ missing.push_back(path); }
        }
        if(missing.empty()){
            opt::amberLoci = amberLoci;
            opt::amberExcludedBed = amberExcludedBed;
            opt::cobaltGcProfile = cobaltGcProfile;
            opt::cobaltExcludedRegions = cobaltExcludedRegions;
            opt::cobaltDiploidBed = cobaltDiploidBed;
        }else if(explicitDir){
            for(const std::string &path : missing){
                std::cerr << SUBPROGRAM << ": HMF resource file " << path << " not found.\n";
            }
            die = true;
        }else{
            std::cerr << SUBPROGRAM << ": warning: HMF resource file " << missing.front()
                      << " not found; using the built-in tumor purity estimate instead of PURPLE.\n";
        }
    }

    // ---- AMBER 整合的參數檢查 ----
    // 兩個必填旗標「全給」或「全不給」，不接受半套：半套會讓 AMBER 靜默不啟用，
    // 而使用者以為啟用了，結果卻與預期不同。
    if(opt::amberLoci.empty() != opt::amberExcludedBed.empty()){
        std::cerr << SUBPROGRAM
                  << ": --amber-loci and --amber-excluded-bed must be given together.\n";
        die = true;
    }

    // AMBER 與 COBALT 都啟用且沒有 --disable-purple 時才跑 PURPLE，由 PURPLE 決定 purity；
    // 否則（沒有 --purity 時）用 longphase-to 內建的 PurityCalculator。
    // --ensembl_data_dir 選填：只用於 QC 的 deleted-gene 計數，不影響 purity／ploidy。
    if(!opt::purpleEnsemblDataDir.empty()){
        std::ifstream openDir((opt::purpleEnsemblDataDir + "/ensembl_gene_data.csv").c_str());
        if(!openDir.is_open()){
            std::cerr << "Ensembl data cache " << opt::purpleEnsemblDataDir
                      << " does not contain ensembl_gene_data.csv.\n\n";
            die = true;
        }
    }

    if(!opt::amberLoci.empty()){
        for(const std::string &path : {opt::amberLoci, opt::amberExcludedBed}){
            std::ifstream openFile(path.c_str());
            if(!openFile.is_open()){
                std::cerr << "File " << path << " not exist.\n\n";
                die = true;
            }
        }

        if(opt::amberOutputDir.empty() != opt::amberSample.empty()){
            std::cerr << SUBPROGRAM
                      << ": --amber-output-dir and --amber-sample must be given together.\n";
            die = true;
        }
    }

    // ---- COBALT 整合的參數檢查（規則同 AMBER）----
    if(opt::cobaltGcProfile.empty() != opt::cobaltExcludedRegions.empty()){
        std::cerr << SUBPROGRAM
                  << ": --cobalt-gc-profile and --cobalt-excluded-regions must be given together.\n";
        die = true;
    }

    if(!opt::cobaltGcProfile.empty()){
        std::vector<std::string> needed = {opt::cobaltGcProfile, opt::cobaltExcludedRegions};
        if(!opt::cobaltDiploidBed.empty()){ needed.push_back(opt::cobaltDiploidBed); }
        for(const std::string &path : needed){
            std::ifstream openFile(path.c_str());
            if(!openFile.is_open()){
                std::cerr << "File " << path << " not exist.\n\n";
                die = true;
            }
        }

        if(opt::cobaltOutputDir.empty() != opt::cobaltSample.empty()){
            std::cerr << SUBPROGRAM
                      << ": --cobalt-output-dir and --cobalt-sample must be given together.\n";
            die = true;
        }
    }

    // PURPLE 只在 AMBER 與 COBALT 都啟用、沒有 --disable-purple、且沒有只給 --purity 時執行；
    // 否則提醒 PURPLE 的選項不會生效。給了 --purity 而沒有 --purple-output-dir 時，即使自行指定了
    // AMBER／COBALT 檔案也不跑 PURPLE（AMBER／COBALT 照使用者的指定執行）。
    const bool skipPurple = opt::disablePurple || (opt::purity >= 0.0 && opt::purpleOutputDir.empty());
    if((skipPurple || opt::amberLoci.empty() || opt::cobaltGcProfile.empty())
       && (!opt::purpleOutputDir.empty() || !opt::purpleSample.empty() || !opt::purpleEnsemblDataDir.empty()
           || !opt::purpleCpDumpDir.empty())){
        std::cerr << SUBPROGRAM
                  << ": warning: the PURPLE options are ignored because PURPLE does not run"
                  << " (--disable-purple, --purity without --purple-output-dir, or the AMBER/COBALT resource files"
                  << " are not available).\n";
    }

    if(opt::bamFile.size() > 1 && opt::enableMethylXgb){
        std::cerr << SUBPROGRAM
                  << ": --methyl-xgb requires exactly one tumor or tumor-mixture BAM. "
                  << "Use a single -b input, or omit --methyl-xgb for multi-BAM phasing.\n";
        die = true;
    }
    
    if ( opt::numThreads < 1 ){
        std::cerr << SUBPROGRAM " invalid threads. value: " 
                  << opt::numThreads 
                  << "\n please check -t, --threads=Num\n";
        die = true;
    }

    if ( opt::distance < 0 ){
        std::cerr << SUBPROGRAM " invalid distance. value: " 
                  << opt::distance 
                  << "\n please check -d or --distance=Num\n";
        die = true;
    }

    if ( opt::connectAdjacent < 0 ){
        std::cerr << SUBPROGRAM " invalid connectAdjacent. value: " 
                  << opt::connectAdjacent 
                  << "\n please check -a, --connectAdjacent=Num\n";
        die = true;
    }
    
    if ( opt::mappingQuality < 0 ){
        std::cerr << SUBPROGRAM " invalid mappingQuality. value: " 
                  << opt::mappingQuality 
                  << "\n please check -m, --mappingQuality=Num\n";
        die = true;
    }
    
    if ( opt::mismatchRate < 0 ){
        std::cerr << SUBPROGRAM " invalid mismatchRate. value: " 
                  << opt::mismatchRate 
                  << "\n please check -x, --mismatchRate=Num\n";
        die = true;
    }
    
    if ( opt::baseQuality < 0 ){
        std::cerr << SUBPROGRAM " invalid baseQuality. value: "
                  << opt::baseQuality
                  << "\n please check -m, --mappingQuality=[0~90]\n";
        die = true;
    }

    if ( opt::edgeWeight < 0 ){
        std::cerr << SUBPROGRAM " invalid edgeWeight. value: "
                  << opt::edgeWeight
                  << "\n please check -e, --edgeWeight=[0~1]\n";
        die = true;
    }

    if ( opt::baseQuality < 0 ){
        std::cerr << SUBPROGRAM " invalid baseQuality. value: "
                  << opt::baseQuality
                  << "\n please check -m, --mappingQuality=[0~90]\n";
        die = true;
    }

    if ( opt::edgeWeight < 0 ){
        std::cerr << SUBPROGRAM " invalid edgeWeight. value: "
                  << opt::edgeWeight
                  << "\n please check -m, --edgeWeight=[0~1]\n";
        die = true;
    }

    if ( opt::edgeThreshold < 0 || opt::edgeThreshold > 1 ){
        std::cerr << SUBPROGRAM " invalid edgeThreshold. value: " 
                  << opt::edgeThreshold 
                  << "\n please check -1, --edgeThreshold=[0~1]\n";
        die = true;
    }
    
    if ( opt::overlapThreshold < 0 || opt::overlapThreshold > 1 ){
        std::cerr << SUBPROGRAM " invalid overlapThreshold. value: " 
                  << opt::overlapThreshold 
                  << "\n please check -L, --overlapThreshold=[0~1]\n";
        die = true;
    }

    if ( opt::methylXgbExplicitEnable && opt::methylXgbExplicitDisable ){
        std::cerr << SUBPROGRAM ": --methyl-xgb and --disable-methyl-xgb cannot be used together.\n";
        die = true;
    }

    // MethylXGB tuning values only take effect with --methyl-xgb, so their range
    // is checked only then. Malformed (non-numeric) values are still rejected
    // while parsing the options above.
    if ( opt::enableMethylXgb ){
        if( !std::isfinite(opt::methylXgbSnvThreshold) || opt::methylXgbSnvThreshold < 0.0 || opt::methylXgbSnvThreshold > 1.0 ){
            std::cerr << SUBPROGRAM " invalid methyl-xgb-snv-threshold. value: "
                      << opt::methylXgbSnvThreshold
                      << "\n please check --methyl-xgb-snv-threshold=[0~1]\n";
            die = true;
        }
        if( !std::isfinite(opt::methylXgbIndelThreshold) || opt::methylXgbIndelThreshold < 0.0 || opt::methylXgbIndelThreshold > 1.0 ){
            std::cerr << SUBPROGRAM " invalid methyl-xgb-indel-threshold. value: "
                      << opt::methylXgbIndelThreshold
                      << "\n please check --methyl-xgb-indel-threshold=[0~1]\n";
            die = true;
        }
        if( opt::methylXgbWindow <= 0 ){
            std::cerr << SUBPROGRAM " invalid methyl-window. value: "
                      << opt::methylXgbWindow
                      << "\n please check --methyl-window=Num\n";
            die = true;
        }
        if( !std::isfinite(opt::methylXgbMethLow) || !std::isfinite(opt::methylXgbMethHigh) || opt::methylXgbMethLow < 0.0 || opt::methylXgbMethHigh < 0.0 || opt::methylXgbMethLow >= opt::methylXgbMethHigh || opt::methylXgbMethHigh > 1.0 ){
            std::cerr << SUBPROGRAM " invalid methyl thresholds. meth-low: "
                      << opt::methylXgbMethLow
                      << " meth-high: "
                      << opt::methylXgbMethHigh
                      << "\n please check --meth-low and --meth-high\n";
            die = true;
        }
    }
    
    if ( opt::readConfidence < 0.5 || opt::readConfidence > 1 ){
        std::cerr << SUBPROGRAM " invalid readConfidence. value: " 
                  << opt::readConfidence 
                  << "\n please check -m, --readConfidence=[0.5~1]\n";
        die = true;
    }
    
    if ( opt::snpConfidence < 0.5 || opt::snpConfidence > 1 ){
        std::cerr << SUBPROGRAM " invalid snpConfidence. value: " 
                  << opt::snpConfidence 
                  << "\n please check -n, --snpConfidence=[0.5~1]\n";
        die = true;
    }
    
    if (opt::callerStr == "clairs_to_ss") {
        opt::caller = Caller::CLAIRS_TO_SS;
    } else if (opt::callerStr == "clairs_to_ssrs") {
        opt::caller = Caller::CLAIRS_TO_SSRS;
    } else if (opt::callerStr == "deepsomatic_to") {
        opt::caller = Caller::DEEPSOMATIC_TO;
    } else {
        std::cerr << SUBPROGRAM ": invalid caller option. Must be one of: clairs_to_ss, clairs_to_ssrs, deepsomatic_to\n";
        die = true;
    }

    if(opt::disableCalling){
        opt::somaticConnectAdjacent = 0;
    }

    if ( !die && !opt::enableMethylXgb && opt::methylXgbTuningSet ){
        std::cerr << SUBPROGRAM ": warning: --methyl-xgb-snv-threshold, --methyl-xgb-indel-threshold, "
                  << "--methyl-window, --meth-high and --meth-low are ignored because --methyl-xgb is not set.\n";
    }

    if (die)
    {
        std::cerr << "\n" << CORRECT_USAGE_MESSAGE;
        exit(EXIT_FAILURE);
    }

}

int PhasingMain(int argc, char** argv, std::string in_version)
{
    PhasingParameters ecParams;
    // set parameters
    PhasingOptions(argc, argv);
    // no file in command line

    ecParams.numThreads=opt::numThreads;
    ecParams.distance=opt::distance;
    ecParams.snpFile=opt::snpFile;
    ecParams.svFile=opt::svFile;
    ecParams.modFile=opt::modFile;
    ecParams.bamFile=opt::bamFile;
    ecParams.fastaFile=opt::fastaFile;
    ecParams.resultPrefix=opt::resultPrefix;
    ecParams.generateDot=opt::generateDot;
    ecParams.phaseIndel=opt::phaseIndel;
    ecParams.caller=opt::caller;
    ecParams.callerStr=opt::callerStr;
    ecParams.disablePonTag=opt::disablePonTag;
    ecParams.disableCalling=opt::disableCalling;
    ecParams.disableRefineSomatic=opt::disableRefineSomatic;
    ecParams.enableMethylXgb=opt::enableMethylXgb;
    
    ecParams.connectAdjacent=opt::connectAdjacent;
    ecParams.mappingQuality=opt::mappingQuality;
    ecParams.mismatchRate=opt::mismatchRate;
    
    ecParams.baseQuality=opt::baseQuality;
    ecParams.edgeWeight=opt::edgeWeight;

    ecParams.edgeThreshold=opt::edgeThreshold;
    ecParams.overlapThreshold=opt::overlapThreshold;
    
    ecParams.snpConfidence=opt::snpConfidence;
    ecParams.readConfidence=opt::readConfidence;
    
    ecParams.ponFile=opt::ponFile;
    ecParams.strictPonFile=opt::strictPonFile;
    
    ecParams.somaticConnectAdjacent=opt::somaticConnectAdjacent;
    ecParams.methylXgbWindow=opt::methylXgbWindow;
    ecParams.methylXgbMethHigh=opt::methylXgbMethHigh;
    ecParams.methylXgbMethLow=opt::methylXgbMethLow;
    ecParams.methylXgbSnvThreshold=opt::methylXgbSnvThreshold;
    ecParams.methylXgbIndelThreshold=opt::methylXgbIndelThreshold;
    
    ecParams.version=in_version;
    ecParams.command=opt::command;
    
    ecParams.outputLOH = opt::outputLOH;
    ecParams.outputSGE = opt::outputSGE;
    ecParams.outputLGE = opt::outputLGE;
    ecParams.outputGE = opt::outputGE;
    ecParams.purity = opt::purity;

    ecParams.amberLoci = opt::amberLoci;
    ecParams.amberExcludedBed = opt::amberExcludedBed;
    ecParams.amberOutputDir = opt::amberOutputDir;
    ecParams.amberSampleId = opt::amberSample;
    ecParams.amberMinBaseQuality = opt::amberMinBaseQuality;
    ecParams.amberMinMapQuality = opt::amberMinMapQuality;
    ecParams.amberCpDumpDir = opt::amberCpDumpDir;

    ecParams.cobaltGcProfile = opt::cobaltGcProfile;
    ecParams.cobaltDiploidBed = opt::cobaltDiploidBed;
    ecParams.cobaltExcludedRegions = opt::cobaltExcludedRegions;
    ecParams.cobaltOutputDir = opt::cobaltOutputDir;
    ecParams.cobaltSampleId = opt::cobaltSample;

    ecParams.purpleEnsemblDataDir = opt::purpleEnsemblDataDir;
    ecParams.purpleOutputDir = opt::purpleOutputDir;
    ecParams.purpleSampleId = opt::purpleSample;
    ecParams.purpleLohFill = opt::purpleLohFill;
    ecParams.purpleLohFillMinCoverage = opt::purpleLohFillMinCoverage;
    ecParams.purpleCpDumpDir = opt::purpleCpDumpDir;
    ecParams.purplePhasedBaf = opt::purplePhasedBaf;
    ecParams.purpleExcludeAllosomes = opt::purpleExcludeAllosomes;
    ecParams.purpleLohTdfWindow = opt::purpleLohTdfWindow;
    ecParams.purpleScaleCorrection = opt::purpleScaleCorrection;
    // 與 parseOptions 的 skipPurple 相同：--disable-purple，或給了 --purity 而沒有 --purple-output-dir。
    ecParams.purpleDisabled = opt::disablePurple || (opt::purity >= 0.0 && opt::purpleOutputDir.empty());
    ecParams.cobaltMinMapQuality = opt::cobaltMinMapQuality;

    PhasingProcess processor(ecParams);

    return 0;
}
