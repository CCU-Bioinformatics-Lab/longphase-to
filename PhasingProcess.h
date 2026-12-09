#ifndef PHASINGPROCESS_H
#define PHASINGPROCESS_H
#include "MethylXgbModel.h"
#include "Util.h"

struct PhasingParameters
{
    int numThreads;
    int distance;
    std::string snpFile;
    std::string svFile;
    std::vector<std::string> bamFile;
    std::string modFile="";
    std::string ponFile="";
    std::string strictPonFile="";
    std::string fastaFile;
    std::string resultPrefix;
    std::string callerStr;
    Caller caller;
    bool generateDot;
    bool phaseIndel;
    bool disablePonTag=true;
    bool disableCalling=false;
    bool disableRefineSomatic=false;
    bool outputLOH = false;  // Whether to output LOH results
    bool outputSGE = false;  // Whether to output SmallGenomicEvent results
    bool outputLGE = false;  // Whether to output LargeGenomicEvent results
    bool outputGE = false;   // Whether to output GenomicEvent results
    bool enableMethylXgb = false;
    
    int connectAdjacent;
    int mappingQuality;
    double mismatchRate;
    
    int baseQuality;
    double edgeWeight;
    
    double snpConfidence;
    double readConfidence;
    
    double edgeThreshold;
    double overlapThreshold;
    
    int somaticConnectAdjacent;
    int methylXgbWindow = 2000;
    float methylXgbMethHigh = 0.8f;
    float methylXgbMethLow = 0.2f;
    double methylXgbSnvThreshold = METHYL_XGB_DEFAULT_SNV_THRESHOLD;
    double methylXgbIndelThreshold = METHYL_XGB_DEFAULT_INDEL_THRESHOLD;
    
    std::string version;
    std::string command;
    
    // If negative, purity is not provided by user and should be estimated
    double purity = -1.0;

    // ---- AMBER/COBALT 整合 ----
    // 使用者沒有指定任何 AMBER／COBALT 檔案時，Phasing.cpp 從 resources/（或 --hmf-resource-dir）
    // 補上全套，PURPLE 預設執行；找不到參考檔時四者皆空 → 不啟用，purity 用內建估計。
    // 使用者自行指定時給了一部分而缺另一部分即報錯，不默默半啟用。
    std::string amberLoci = "";
    std::string amberExcludedBed = "";
    std::string amberOutputDir = "";
    std::string amberSampleId = "";
    int amberMinBaseQuality = 13;   // amber::DEFAULT_MIN_BASE_QUALITY
    int amberMinMapQuality = 50;    // amber::DEFAULT_MIN_MAPPING_QUALITY
    std::string amberCpDumpDir = "";

    // COBALT 的三個必填資源 + 選用輸出。
    std::string cobaltGcProfile = "";
    std::string cobaltDiploidBed = "";
    std::string cobaltExcludedRegions = "";
    std::string cobaltOutputDir = "";
    std::string cobaltSampleId = "";
    int cobaltMinMapQuality = 10;   // cobalt::DEFAULT -min_quality

    // PURPLE 整合。PURPLE **不讀 BAM**，消費的是 AMBER/COBALT 的結果，
    // 因此它接在兩者的 postscan 之後，不參與共用掃描。
    //
    // 刻意**沒有** ref_genome 欄位：purple_port 用 -ref_genome 只為了讀 .fai 取
    // 染色體長度，而此處長度直接取自 cobaltPrescan.chromosomes（來源是 BAM
    // header @SQ）。只要 BAM 與 -r 用的是同一份參考基因體，兩者的 contig 長度就相同，
    // 故不必再要求使用者給一次參考基因體。
    //
    // 中間檔案預設不落地：AMBER/COBALT 的 stage 輸出改以記憶體交給 PURPLE，
    // 只有在使用者明確給了 amberOutputDir / cobaltOutputDir 時才會寫出。
    std::string purpleEnsemblDataDir = "";
    std::string purpleOutputDir = "";
    std::string purpleSampleId = "";
    std::string purpleCpDumpDir = "";
    // 用 longphase-to 的 LOH 段補回 AMBER 在高純度漏掉的 BAF 觀測（purple/PurpleLohFill.h）。
    // 預設開啟；--disable-purple-loh-fill 關閉。
    bool purpleLohFill = true;
    double purpleLohFillMinCoverage = 0.8;  // --purple-loh-fill-min-coverage
    // 以第一輪 phased SNV 的 haplotype 方向 HMM 估擬合段的 BAF，取代逐位點折疊的中位數
    // （purple/PurplePhasedBaf.h）。預設開啟；--disable-purple-phased-baf 關閉。
    bool purplePhasedBaf = true;
    // tumor-only 不以 X、Y 擬合純度（PURPLE 4.0～4.3 與官方 README 的 tumor-only 行為）。
    // 預設開啟；--disable-purple-exclude-allosomes 關閉（同 4.4，只排除 Y）。
    bool purpleExcludeAllosomes = true;
    // 以 LOH 段的 tumor DNA fraction 限制 PURPLE 的候選（purple/PurpleLohTdf.h），只在 phased 段 BAF 開啟時生效。
    // 預設開啟；--disable-purple-loh-tdf-window 關閉。
    bool purpleLohTdfWindow = true;
    // 段格點尺度檢查與改值（purple/PurpleScaleCheck.h），只在 LOH-TDF 窗有效時改值。
    // 預設開啟；--disable-purple-scale-correction 關閉。
    bool purpleScaleCorrection = true;

    // --disable-purple：purity 改用內建的 PurityCalculator。
    bool purpleDisabled = false;

    bool amberEnabled() const { return !amberLoci.empty(); }
    bool cobaltEnabled() const { return !cobaltGcProfile.empty(); }
    // PURPLE 需要 AMBER 與 COBALT 兩邊的結果，缺一不可。Ensembl cache 選填（只用於 QC 計數）。
    bool purpleEnabled() const {
        return !purpleDisabled && amberEnabled() && cobaltEnabled();
    }
};

class PhasingProcess
{

    public:
        PhasingProcess(PhasingParameters params);
        ~PhasingProcess();

};


#endif
