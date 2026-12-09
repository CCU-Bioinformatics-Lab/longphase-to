#include "PhasingProcess.h"
#include "PhasingGraph.h"
#include "ParsingBam.h"
#include "SomaticRefinementPolicy.h"

#include <set>

#include "amber/AmberPipeline.h"
#include "amber/SharedScanSink.h"
#include "purple/PurplePipeline.h"
#include "purple/PurpleInputAdapter.h"
#include "cobalt/CobaltConstants.h"
#include "cobalt/CobaltPipeline.h"
#include "cobalt/ReadDepth.h"
#include "common/CpDump.h"
#include "common/HumanChromosome.h"

#include <cmath>
#include <htslib/faidx.h>
#include <htslib/sam.h>

// 內建 HMF 參考檔是 GRCh38。GC profile 每條 1–22 號染色體的 contig 名稱必須出現在 -r 的參考序列，
// 而且最後一個 1 kb window 的起點必須等於 floor((contig 長度 − 1) / 1000) × 1000。
// 不符合時回傳原因（PURPLE 改用內建估計）；符合時回傳空字串。
static std::string referenceMismatch(const cobalt::GcProfileData &gcData, const std::string &fastaFile)
{
    faidx_t *fai = fai_load(fastaFile.c_str());
    if(fai == nullptr){
        return "cannot read the index of " + fastaFile;
    }
    std::string reason;
    for(const std::vector<cobalt::GcProfile> &windows : gcData.byChromosome){
        if(windows.empty()){
            continue;
        }
        const std::string &name = windows.front().chromosome;
        const std::string shortName = lp::stripChrPrefix(name);
        if(shortName == "X" || shortName == "Y"){
            continue;
        }
        if(!faidx_has_seq(fai, name.c_str())){
            reason = "the reference has no contig named " + name + " (the HMF resource files are GRCh38)";
            break;
        }
        const long long length = faidx_seq_len(fai, name.c_str());
        const long long lastWindowStart = windows.back().start - 1;
        if(length <= 0 || (length - 1) / 1000 * 1000 != lastWindowStart){
            reason = "the length of " + name + " in the reference (" + std::to_string(length)
                     + ") does not match the GRCh38 HMF resource files";
            break;
        }
    }
    fai_destroy(fai);
    return reason;
}

// AMBER 與 COBALT 的染色體清單取自第一個 BAM 的 header（1–22、X、Y）。多個 BAM 合併使用時，
// 其餘 BAM 的這些 @SQ（名稱、長度、順序）必須相同，結果才等同把它們合成一個 BAM。
// 不同時回傳原因（PURPLE 改用內建估計）；相同時回傳空字串。
static std::string bamDictionaryMismatch(const std::vector<std::string> &bamFiles)
{
    std::vector<std::pair<std::string, long long>> first;
    for(std::size_t b = 0; b < bamFiles.size(); ++b){
        samFile *fp = sam_open(bamFiles[b].c_str(), "r");
        sam_hdr_t *hdr = fp == nullptr ? nullptr : sam_hdr_read(fp);
        if(hdr == nullptr){
            if(fp != nullptr){ sam_close(fp); }
            return "cannot read the header of " + bamFiles[b];
        }
        std::vector<std::pair<std::string, long long>> dictionary;
        for(int i = 0; i < sam_hdr_nref(hdr); ++i){
            const char *name = sam_hdr_tid2name(hdr, i);
            if(name != nullptr && lp::isHumanChromosome(name)){
                dictionary.emplace_back(name, static_cast<long long>(sam_hdr_tid2len(hdr, i)));
            }
        }
        sam_hdr_destroy(hdr);
        sam_close(fp);
        if(b == 0){
            first.swap(dictionary);
        }else if(dictionary != first){
            return "the chromosomes in the header of " + bamFiles[b] + " differ from those of " + bamFiles.front();
        }
    }
    return "";
}

PhasingProcess::PhasingProcess(PhasingParameters params)
{
    std::cerr<< "LongPhase-TO Ver " << params.version << "\n";
    std::cerr<< "\n";
    std::cerr<< "--- File Parameter --- \n";
    std::cerr<< "SNP File       : " << params.snpFile       << "\n";
    std::cerr<< "SV  File       : " << params.svFile        << "\n";
    std::cerr<< "MOD File       : " << params.modFile       << "\n";
    std::cerr<< "PON File       : " << params.ponFile       << "\n";
    std::cerr<< "Strict PON File: " << params.strictPonFile << "\n";
    std::cerr<< "REF File       : " << params.fastaFile     << "\n";
    std::cerr<< "Output Prefix  : " << params.resultPrefix  << "\n";
    std::cerr<< "Generate Dot   : " << ( params.generateDot ? "True" : "False" ) << "\n";
    std::cerr<< "Output LOH     : " << ( params.outputLOH ? "True" : "False" ) << "\n";
    std::cerr<< "Output SGE     : " << ( params.outputSGE ? "True" : "False" ) << "\n";
    std::cerr<< "Output LGE     : " << ( params.outputLGE ? "True" : "False" ) << "\n";
    std::cerr<< "Output GE      : " << ( params.outputGE ? "True" : "False" ) << "\n";
    std::cerr<< "BAM File       : ";
    for( auto file : params.bamFile){
        std::cerr<< file <<" " ;
    }
    std::cerr << "\n";

    std::cerr<< "\n";
    std::cerr<< "--- Phasing Parameter --- \n";
    std::cerr<< "Caller             : " << params.callerStr << "\n";
    std::cerr<< "Phase Indel        : " << ( params.phaseIndel ? "True" : "False" )  << "\n";
    std::cerr<< "Distance Threshold : " << params.distance        << "\n";
    std::cerr<< "Connect Adjacent   : " << params.connectAdjacent << "\n";
    std::cerr<< "Somatic Connect Adjacent   : " << params.somaticConnectAdjacent << "\n";
    std::cerr<< "Edge Threshold     : " << params.edgeThreshold   << "\n";
    std::cerr<< "Overlap Threshold  : " << params.overlapThreshold   << "\n";
    std::cerr<< "Mapping Quality    : " << params.mappingQuality  << "\n";
    std::cerr<< "Mismatch Rate      : " << params.mismatchRate  << "\n";
    std::cerr<< "Variant Confidence : " << params.snpConfidence   << "\n";
    std::cerr<< "ReadTag Confidence : " << params.readConfidence  << "\n";
    std::cerr<< "\n";

    std::cerr<< "--- Methylation XGBoost Parameter --- \n";
    std::cerr<< "Methyl XGBoost    : " << ( params.enableMethylXgb ? "True" : "False" ) << "\n";
    if(params.enableMethylXgb){
        std::cerr<< "Model Source      : embedded C++\n";
        std::cerr<< "SNV/indel Cutoff : " << params.methylXgbSnvThreshold
                 << "/" << params.methylXgbIndelThreshold << "\n";
        std::cerr<< "Purity Eligibility: <= " << somatic_refinement::kMethylXgbMaxPurity << "\n";
        std::cerr<< "Methyl Window     : " << params.methylXgbWindow << "\n";
        std::cerr<< "Meth High/Low     : " << params.methylXgbMethHigh << "/" << params.methylXgbMethLow << "\n";
    }
    std::cerr<< "\n";

    std::time_t processBegin = time(NULL);

    // load SNP vcf file
    std::time_t begin = time(NULL);
    std::cerr<< "parsing VCF ... ";
    SnpParser snpFile(params);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // load PON vcf and strict PON vcf file
    begin = time(NULL);
    std::cerr<< "parsing PON VCF ... ";
    snpFile.setGermline(params.ponFile, params.strictPonFile);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // load SV vcf file
    begin = time(NULL);
    std::cerr<< "parsing SV VCF ... ";
    SVParser svFile(params, snpFile);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    //Parse mod vcf file
	begin = time(NULL);
	std::cerr<< "parsing Meth VCF ... ";
    METHParser modFile(params, snpFile, svFile);
	std::cerr<< difftime(time(NULL), begin) << "s\n";

    // parsing ref fasta
    begin = time(NULL);
    std::cerr<< "reading reference ... ";
    std::vector<int> last_pos;
    for(auto chr :snpFile.getChrVec()){
        last_pos.push_back(snpFile.getLastSNP(chr));
    }
    FastaParser fastaParser(params.fastaFile, snpFile.getChrVec(), last_pos, params.numThreads);
    std::cerr<< difftime(time(NULL), begin) << "s\n";

    // get all detected chromosome
    std::vector<std::string> chrName = snpFile.getChrVec();

    // record chromosome info
    std::map<std::string, ChrInfo> chrInfoMap;
    // Initialize chrInfoMap entries for each chromosome name in advance
    // to avoid potential issues during parallel processing later
    for (std::vector<std::string>::iterator chrIter = chrName.begin(); chrIter != chrName.end(); chrIter++)    {
        chrInfoMap[*chrIter] = ChrInfo();
    }

    // init data structure and get core n
    htsThreadPool threadPool = {NULL, 0};

    // creat thread pool
    if (!(threadPool.pool = hts_tpool_init(params.numThreads))) {
        fprintf(stderr, "Error creating thread pool\n");
    }
    if (!params.disableCalling){
        std::cerr << "parsing BAM, somatic calling, and phasing" << std::endl;
    }else{
        std::cerr << "parsing BAM, and phasing" << std::endl;
    }
    begin = time(NULL);

    // ---- AMBER prescan ----
    //
    // CP-A1 → CP-A2b 全部在共用走訪之前完成，產出 evidence 與 RegionTask。
    // 之後每條染色體各自建一個 ContigSink，由共用走訪把 read 路由進去。
    amber::PipelineConfig amberCfg;
    amber::PrescanResult amberPrescan;
    // postscan 的結果要活過下面的 if 區塊：PURPLE 直接吃它，不經過檔案。
    amber::PostscanResult amberResult;
    std::vector<amber::ContigSink *> amberSinks(chrName.size(), nullptr);
    std::vector<std::string> scanContigs = chrName;

    // AMBER／COBALT 的 prescan 失敗或參考序列不是 GRCh38 時，在共用走訪前就停用兩者（見下方），
    // purity 改用內建估計；longphase-to 自身的走訪與 --disable-purple 相同。
    std::string acpFailure;
    if(params.bamFile.size() > 1 && (params.amberEnabled() || params.cobaltEnabled())){
        acpFailure = bamDictionaryMismatch(params.bamFile);
    }
    if(params.amberEnabled() && acpFailure.empty()) try {
        amberCfg.lociPath = params.amberLoci;
        amberCfg.bedPath = params.amberExcludedBed;
        amberCfg.tumorBam = params.bamFile.front();
        amberCfg.outputDir = params.amberOutputDir;
        // PURPLE 啟用時中間檔案預設不落地——PURPLE 改吃記憶體結果，
        // 使用者要檔案就明確給 output dir。PURPLE 未啟用時維持既有行為。
        amberCfg.writeStageOutputs = !params.amberOutputDir.empty() || !params.purpleEnabled();
        amberCfg.sampleId = params.amberSampleId;
        amberCfg.minBaseQuality = params.amberMinBaseQuality;
        amberCfg.minMappingQuality = params.amberMinMapQuality;
        amberCfg.threads = params.numThreads;

        lp::CpDump::setDir(params.amberCpDumpDir);

        begin = time(NULL);
        std::cerr<< "AMBER prescan ... ";
        amberPrescan = amber::prescan(amberCfg);
        std::cerr<< difftime(time(NULL), begin) << "s\n";

        // 掃描的 contig 清單 = 候選 VCF 的 contig ∪ AMBER 的 contig。
        // 候選 VCF 沒有的 contig 仍必須被掃描，否則該 contig 上的 AMBER 位點整條缺席。
        const std::vector<std::pair<std::string, std::pair<std::size_t, std::size_t>>> taskIndex =
                amber::indexTasksByChromosome(amberPrescan.tasks);

        std::set<std::string> vcfContigs(chrName.begin(), chrName.end());
        for(const auto &entry : taskIndex){
            if(vcfContigs.find(entry.first) == vcfContigs.end()){
                scanContigs.push_back(entry.first);
            }
        }

        // sink 的擁有權放在這個 vector，索引與 scanContigs 對齊。
        // 先一次配置完，迴圈內不再有任何容器改動 → 平行迴圈無共享寫入。
        amberSinks.assign(scanContigs.size(), nullptr);
        for(const auto &entry : taskIndex){
            const std::size_t slot = std::find(scanContigs.begin(), scanContigs.end(), entry.first)
                    - scanContigs.begin();
            if(slot >= scanContigs.size()){
                continue;
            }
            amberSinks[slot] = new amber::ContigSink(
                    amberPrescan.tasks.data() + entry.second.first,
                    amberPrescan.tasks.data() + entry.second.second,
                    amberCfg.minMappingQuality, amberCfg.minBaseQuality);
        }
    } catch(const std::exception &e) {
        acpFailure = std::string("AMBER prescan failed: ") + e.what();
    }

    // ---- COBALT prescan ----
    //
    // CP-C1 → CP-C5 在共用走訪之前完成。與 AMBER 不同的是 COBALT 只需要**一個**
    // 全域 accumulator：ReadDepthAccumulator 內部依染色體分槽、各槽自己的 atomic
    // 陣列，故不同執行緒寫不同染色體的槽互不干擾。
    cobalt::PipelineConfig cobaltCfg;
    cobalt::PrescanResult cobaltPrescan;
    cobalt::PostscanResult cobaltResult;
    std::unique_ptr<cobalt::ReadDepthAccumulator> cobaltAccumulator;
    std::vector<cobalt::DepthSink *> cobaltSinks;
    std::map<std::string, int> cobaltContigLength;

    if(params.cobaltEnabled() && acpFailure.empty()) try {
        cobaltCfg.bamPath = params.bamFile.front();
        cobaltCfg.gcProfile = params.cobaltGcProfile;
        cobaltCfg.diploidBed = params.cobaltDiploidBed;
        cobaltCfg.excludedPath = params.cobaltExcludedRegions;
        cobaltCfg.outputDir = params.cobaltOutputDir.empty() ? "." : params.cobaltOutputDir;
        // 同上。COBALT 的 outputDir 預設為 "."（會寫進工作目錄），
        // 因此這裡必須靠 writeStageOutputs 才關得掉。
        cobaltCfg.writeStageOutputs = !params.cobaltOutputDir.empty() || !params.purpleEnabled();
        cobaltCfg.sampleId = params.cobaltSampleId.empty() ? "tumor" : params.cobaltSampleId;
        cobaltCfg.minMappingQuality = params.cobaltMinMapQuality;
        cobaltCfg.threads = params.numThreads;

        if(!params.amberEnabled()){
            lp::CpDump::setDir(params.amberCpDumpDir);
        }

        begin = time(NULL);
        std::cerr<< "COBALT prescan ... ";
        cobaltPrescan = cobalt::prescan(cobaltCfg);
        std::cerr<< difftime(time(NULL), begin) << "s\n";

        // COBALT 的 contig 來自 BAM header @SQ 過濾 isHumanChromosome（CobaltApplication.cpp:38-59），
        // 與候選 VCF、AMBER 的清單都可能不同 ⇒ 併進 scanContigs。
        std::set<std::string> known(scanContigs.begin(), scanContigs.end());
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            cobaltContigLength[c.name] = c.length;
            if(known.insert(c.name).second){
                scanContigs.push_back(c.name);
            }
        }

        cobaltAccumulator.reset(new cobalt::ReadDepthAccumulator(cobalt::WINDOW_SIZE));
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            cobaltAccumulator->addChromosome(c.name, c.length);
        }
    } catch(const std::exception &e) {
        acpFailure = std::string("COBALT prescan failed: ") + e.what();
    }

    if(acpFailure.empty() && params.purpleEnabled()){
        acpFailure = referenceMismatch(cobaltPrescan.gcData, params.fastaFile);
    }
    if(!acpFailure.empty()){
        std::cerr << "\nwarning: " << acpFailure << ";\n"
                  << "         skipping AMBER/COBALT/PURPLE and using the built-in tumor purity estimate.\n";
        for(amber::ContigSink *sink : amberSinks){
            delete sink;
        }
        amberSinks.assign(chrName.size(), nullptr);
        scanContigs = chrName;
        cobaltAccumulator.reset();
        cobaltContigLength.clear();
        params.amberLoci.clear();
        params.amberExcludedBed.clear();
        params.cobaltGcProfile.clear();
        params.cobaltExcludedRegions.clear();
    }

    // scanContigs 可能因 COBALT 而變長，amberSinks 的索引必須重新對齊
    amberSinks.resize(scanContigs.size(), nullptr);
    cobaltSinks.assign(scanContigs.size(), nullptr);
    if(params.cobaltEnabled()){
        for(std::size_t i = 0; i < scanContigs.size(); i++){
            std::map<std::string, int>::const_iterator found = cobaltContigLength.find(scanContigs[i]);
            if(found == cobaltContigLength.end()){
                continue;   // 此 contig 不在 COBALT 的清單內（非人類染色體）
            }
            cobaltSinks[i] = new cobalt::DepthSink(*cobaltAccumulator, scanContigs[i], found->second,
                    cobaltCfg.minMappingQuality, cobaltCfg.includeDuplicates);
        }
    }

    // loop all chromosome
    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(int scanIdx = 0; scanIdx < static_cast<int>(scanContigs.size()); scanIdx++ ){

        // 取副本：VairiantGraph 的建構子要的是 std::string&（非 const）
        std::string contigName = scanContigs[scanIdx];
        std::time_t chrbegin = time(NULL);
        amber::ContigSink *amberSink = amberSinks[scanIdx];
        cobalt::DepthSink *cobaltSink = cobaltSinks[scanIdx];

        // get lase SNP variant position
        // scanContigs 的尾段可能是 AMBER 專屬的 contig，那些不在 snpFile 內。
        int lastSNPpos = (scanIdx < static_cast<int>(chrName.size()))
                ? snpFile.getLastSNP(contigName) : -1;

        // 共用走訪的右界
        int scanRightEdge = lastSNPpos;
        if( amberSink != nullptr ){
            scanRightEdge = std::max(scanRightEdge, amberSink->maxTaskEnd());
        }
        // COBALT 要每個 window 都被看到 ⇒ 右界推到整條 contig。
        // 放寬右界只會在尾端追加記錄，LongPhase-TO 自身的 read 集合由 direct_detect_alleles 內的閘門保持不變。
        if( cobaltSink != nullptr ){
            scanRightEdge = std::max(scanRightEdge, cobaltContigLength[contigName]);
        }

        // therer is no variant on SNP file.
        if( lastSNPpos == -1 ){
            // 沒有候選變異的 contig 仍必須被掃描給 AMBER／COBALT，只跳過 clip／graph／phasing。
            // BamParser 在此建不出來（建構子對空 variant map 直接 exit(1)），
            // 故走另一個進入點。
            if( (amberSink != nullptr || cobaltSink != nullptr) && scanRightEdge > 0 ){
                // 與 direct_detect_alleles 相同，所有 -b BAM 的 read 都送入
                for(const std::string &bamFile : params.bamFile){
                    if(amberSink != nullptr){ amberSink->restartInput(); }
                    consumerOnlyContigScan(bamFile, contigName, scanRightEdge,
                            threadPool, params, amberSink, cobaltSink);
                }
            }
            continue;
        }

        ChrInfo &chrInfo = chrInfoMap[contigName];

	    // fetch chromosome string
        std::string chr_reference = fastaParser.chrString.at(contigName);
        // create a bam parser object and prepare to fetch varint from each vcf file
	    BamParser *bamParser = new BamParser(contigName, params.bamFile, snpFile, svFile, modFile, chr_reference);
        // use to store variant
        std::vector<ReadVariant> *readVariantVec = new std::vector<ReadVariant>();
        // run fetch variant process
        bamParser->direct_detect_alleles(lastSNPpos, scanRightEdge, threadPool, params, *readVariantVec, chrInfo.clipCount, chr_reference, amberSink, cobaltSink);
        // free memory
        delete bamParser;

        const bool hasPhasingVariant = std::any_of(
            readVariantVec->begin(),
            readVariantVec->end(),
            [](const ReadVariant &read) { return !read.variantVec.empty(); }
        );
        // BAM files are partial or no read supports a phasing variant on this chromosome.
        if(!hasPhasingVariant){
            delete readVariantVec;
            continue;
        }

        // create a clip object and prepare to detect Interval
        Clip *clip = new Clip(contigName);
        // get the interval of the genomic event
        clip->detectGenomicEventInterval(chrInfo.clipCount, chrInfo.largeGenomicEventInterval, chrInfo.smallGenomicEventRegion);
        // get the region of the LOH
        clip->detectLOHRegion(snpFile, chrInfo.LOHSegments);
        // free memory
        delete clip;

        // create a graph object and prepare to phasing.
        VairiantGraph *vGraph = new VairiantGraph(chr_reference, params, contigName);
        chrInfo.vGraph = vGraph;
        // trans read-snp info to edge info
        vGraph->addEdge(readVariantVec, chrInfo.LOHSegments);
        if(!params.disableCalling){
            // run somatic calling algorithm
            vGraph->somaticCalling(snpFile.getVariants(contigName));
        }else{
            vGraph->tagSomatic(snpFile.getVariants(contigName));
        }
        // run main algorithm
        vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, &chrInfo.ploidyRatioMap);
        std::cerr<< "(" << contigName << "," << difftime(time(NULL), chrbegin) << "s)";
    }

    // ---- AMBER postscan ----
    //
    // CP-A3 → CP-A9 與三個 stage 輸出。呼叫的是 amber_port 用的同一組函式。
    // PURPLE 這條路之後任何一步失敗（例如 BAF／depth 點數太少，分段丟例外）都不中斷：
    // 印警告並改用內建的 PurityCalculator，與 --disable-purple 相同。
    bool purpleOk = params.purpleEnabled();
    auto purpleFailed = [&](const char *stage, const std::exception &e){
        const std::string what = e.what();
        // AMBER／COBALT 分段在點數少於 100000 時丟這個例外（未實作的 uniform penalty 分支），
        // 對使用者而言是「資料太稀疏」：覆蓋度不足或只有部分區域（panel、targeted）。
        const std::size_t sparse = what.find("uniform penalty branch is not implemented");
        if(sparse != std::string::npos){
            const std::size_t count = what.find("totalCount=");
            std::cerr << "\nwarning: " << stage << " failed: too few data points to segment"
                      << (count == std::string::npos ? std::string() : " (" + what.substr(count) + ", at least 100000 needed)")
                      << ";\n         the coverage may be too low or limited to part of the genome.\n";
        }else{
            std::cerr << "\nwarning: " << stage << " failed: " << what << "\n";
        }
        if(purpleOk){
            std::cerr << "         using the built-in tumor purity estimate instead of PURPLE.\n";
        }
        purpleOk = false;
    };

    if(params.amberEnabled()) try {
        std::cerr << std::endl;

        // 每條染色體一個 sink，各自持有自己的計數。兩個計數器都是整數加總，
        // 與相加順序無關（BamEvidenceReader.cpp:284-289 的同一個論證）。
        amber::BamScanStats amberStats;
        for(amber::ContigSink *sink : amberSinks){
            if(sink == nullptr){
                continue;
            }
            amberStats.recordsConsumed += sink->stats().recordsConsumed;
            amberStats.nonAcgtnBases += sink->stats().nonAcgtnBases;
        }

        // recordsConsumed 的語義與 amber_port 不同：此處是「通過 slicer
        // filter 的 read 數」，amber_port 是「per-region 造訪次數」。刻意不重現，
        // 該欄位不進任何 checkpoint 或 stage 輸出。
        std::fprintf(stderr, "AMBER shared scan: consumed %llu reads (per-read, not per-region), "
                "non-ACGTN bases at evaluated positions: %llu\n",
                static_cast<unsigned long long>(amberStats.recordsConsumed),
                static_cast<unsigned long long>(amberStats.nonAcgtnBases));

        for(amber::ContigSink *sink : amberSinks){
            delete sink;
        }
        amberSinks.clear();

        begin = time(NULL);
        std::cerr<< "AMBER postscan ... ";
        amberResult = amber::postscan(amberCfg, amberPrescan.evidence, amberStats);
        std::cerr<< difftime(time(NULL), begin) << "s\n";
    } catch(const std::exception &e) {
        purpleFailed("AMBER postscan", e);
    }

    // ---- COBALT postscan ----
    //
    // CP-C6 → CP-C14 與三個 stage 輸出。呼叫的是 cobalt_port 用的同一組函式。
    // depths 由 accumulator 依 prescan 的 chromosomes 順序取出——**該順序取自
    // BAM header @SQ，與共用走訪的 contig 順序無關**，
    // 因此 scanContigs 的排法不影響 COBALT 的任何輸出。
    if(params.cobaltEnabled()) try {
        std::cerr << std::endl;

        for(cobalt::DepthSink *sink : cobaltSinks){
            delete sink;
        }
        cobaltSinks.clear();

        std::vector<cobalt::DepthReading> depths;
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            std::vector<cobalt::DepthReading> v =
                    cobaltAccumulator->getChromosomeReadDepths(c.name);
            depths.insert(depths.end(), std::make_move_iterator(v.begin()),
                    std::make_move_iterator(v.end()));
        }

        begin = time(NULL);
        std::cerr<< "COBALT postscan ... ";
        cobaltResult = cobalt::postscan(cobaltCfg, cobaltPrescan, depths);
        std::cerr<< difftime(time(NULL), begin) << "s\n";
    } catch(const std::exception &e) {
        purpleFailed("COBALT postscan", e);
    }

    // ---- PURPLE（記憶體接手）----
    //
    // PURPLE 不讀 BAM，所以不參與共用掃描；它接在 AMBER 與 COBALT 的 postscan
    // 之後，直接吃兩者的記憶體結果。buildInputsFromMemory 會重現寫檔端的四位
    // 小數捨入，因此這條路徑與「寫出五個 stage 檔案再讀回」等價——理由見
    // purple/PurpleInputAdapter.h。
    //
    // 染色體長度取自 cobaltPrescan.chromosomes，其來源是 BAM header @SQ
    // （cobalt/CobaltPipeline.cpp 的 loadChromosomes），因此不需要 -ref_genome。
    // PURPLE 的最佳解決定 purity（見下方「PURPLE → purity」），purity 又決定第二輪 phasing 與
    // methyl XGBoost refinement；phased 段 BAF 還需要第一輪 phasing 的結果。所以輸入在這裡備妥，
    // PURPLE 在第一輪 phasing 之後、refinement 之前執行。LOH 段在這裡先複製一份。
    purple::PipelineConfig purpleCfg;
    purple::InputData purpleInputs;
    purple::ChromosomeLengths purpleLengths;
    purple::LohFillInput purpleLohFill;
    // PURPLE 未啟用或前面失敗時不跑，purity 走內建的 PurityCalculator（見下方）。
    if(purpleOk) try {
        for(const cobalt::ChromosomeSpec &c : cobaltPrescan.chromosomes){
            purpleLengths[c.name] = c.length;
        }

        purpleCfg.sampleId = params.purpleSampleId.empty() ? params.amberSampleId : params.purpleSampleId;
        purpleCfg.ensemblDataDir = params.purpleEnsemblDataDir;
        purpleCfg.outputDir = params.purpleOutputDir;
        purpleCfg.threads = params.numThreads;
        purpleCfg.excludeAllosomes = params.purpleExcludeAllosomes;
        purpleCfg.lohTdfWindow = params.purpleLohTdfWindow;
        purpleCfg.scaleCorrection = params.purpleScaleCorrection;
        // refGenome 刻意留空：長度已由 lengths 提供。

        lp::CpDump::setDir(params.purpleCpDumpDir);
        purpleInputs = purple::buildInputsFromMemory(
                purpleCfg.sampleId,
                amberResult.bafs, amberResult.segmentation,
                cobaltResult.ratios, cobaltResult.segmentation,
                amberResult.contamination);
        // LOH 補回：LOH 段取自共用走訪中算好的 chrInfo.LOHSegments（與 --loh 寫出的
        // _LOH.bed 同一份資料，ParsingBam.cpp 的 writeLOHSegments），位點清單用
        // --amber-loci 的原始檔（不套 tumor-only blacklist，見 purple/PurpleLohFill.h）。
        if(params.purpleLohFill){
            for(const auto &entry : chrInfoMap){
                const std::string chromosome = lp::stripChrPrefix(entry.first);
                for(const auto &segment : entry.second.LOHSegments){
                    purpleLohFill.lohSpans[chromosome].push_back({segment.start, segment.end});
                }
            }
            purpleLohFill.panelPositions = purple::loadPanelPositions(params.amberLoci);
            purpleLohFill.minCoverage = params.purpleLohFillMinCoverage;
        }
    } catch(const std::exception &e) {
        purpleFailed("PURPLE input preparation", e);
    }

    double purity = params.purity;
    if(purpleOk) try {
        // ---- PURPLE → purity ----
        // phased 段 BAF 取第一輪 phasing 的結果：先複製一份再 export（exportPhasingResult 只改寫傳入的
        // PosPhasingResult，不動 graph），沒有第二輪時這份副本與最終 export 相同。取 VCF 會寫成
        // GT 0|1／1|0 且有 PS 的 SNV（ParsingBam.cpp writeLine：GT＝genotype[0]，PS＝phaseSet[0] + 1，
        // phaseSet ≤ 0 時寫 "."）。posPhasingResult 的 key 是 0-based，AMBER 是 1-based。
        std::cerr << std::endl;
        std::time_t purpleBegin = time(NULL);
        std::cerr << "PURPLE ... ";
        purple::PhasedSnvMap phased;
        if(params.purplePhasedBaf){
            std::vector<std::string> phasedChromosomes;
            for(const auto &entry : chrInfoMap){
                phasedChromosomes.push_back(entry.first);
                phased[lp::stripChrPrefix(entry.first)];
            }
            #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
            for(int chrIdx = 0; chrIdx < static_cast<int>(phasedChromosomes.size()); chrIdx++){
                ChrInfo &chrInfo = chrInfoMap.at(phasedChromosomes[chrIdx]);
                PosPhasingResult firstRound = chrInfo.posPhasingResult;
                if(chrInfo.vGraph != nullptr){ chrInfo.vGraph->exportPhasingResult(firstRound, chrInfo.LOHSegments); }
                auto &target = phased.at(lp::stripChrPrefix(phasedChromosomes[chrIdx]));
                for(const auto &posEntry : firstRound){
                    const PhasingResult &r = posEntry.second;
                    if(r.type != SNP || r.genotype.empty() || r.phaseSet.empty() || r.phaseSet[0] <= 0){ continue; }
                    if(r.genotype[0] != "0|1" && r.genotype[0] != "1|0"){ continue; }
                    target[posEntry.first + 1] = {r.genotype[0] == "1|0", r.phaseSet[0]};
                }
            }
        }
        const purple::BestFit purpleFit = purple::runFromInputs(purpleCfg, purpleInputs, purpleLengths,
                params.purpleLohFill ? &purpleLohFill : nullptr, params.purplePhasedBaf ? &phased : nullptr);
        std::cerr<< difftime(time(NULL), purpleBegin) << "s\n";

        // purity 沿用舊介面的名稱，值是 tumor DNA fraction：TDF = p·ψ / (p·ψ + 2(1 − p))，
        // p、ψ 為 PURPLE 最佳解的 purity 與 ploidy。0.7／0.9 的 refinement 門檻定在這個尺度上。
        // 沒有 PURPLE 時改用 PurityCalculator（PhasingGraph.h），即 v1.1.3 的估計。
        const double purplePurity = purpleFit.fit.purity;
        const double purplePloidy = purpleFit.fit.ploidy;
        const double purpleTdf = purplePurity * purplePloidy / (purplePurity * purplePloidy + 2 * (1 - purplePurity));
        std::cerr << "PURPLE purity " << purplePurity << ", ploidy " << purplePloidy
                  << ", tumor DNA fraction " << purpleTdf << "\n";
        if (!std::isfinite(purpleTdf) || purpleTdf <= 0.0 || purpleTdf > 1.0) {
            throw std::runtime_error("tumor DNA fraction " + std::to_string(purpleTdf) + " is outside (0, 1]");
        }
        if (purity < 0.0) {
            purity = purpleTdf;
        }
    } catch(const std::exception &e) {
        purpleFailed("PURPLE", e);
    }
    if (!purpleOk && purity < 0.0) {
        // 內建估計（--disable-purple，或 PURPLE 無法執行時）：與 v1.1.3 相同的 PurityCalculator。
        std::map<std::string, std::map<double, int>> mergedPloidyRatioMap;
        for (const auto& chrInfo : chrInfoMap) {
            mergedPloidyRatioMap[chrInfo.first] = chrInfo.second.ploidyRatioMap;
        }
        purity = PurityCalculator::getPurity(mergedPloidyRatioMap, params.resultPrefix, params.caller, chrInfoMap, fastaParser.chrLength);
    }
    std::cerr << std::endl;
    std::cerr << "purity: " << purity << (params.purity >= 0.0 ? " (--purity)" : "") << std::endl;
    const somatic_refinement::Plan refinementPlan =
        somatic_refinement::makeResolvedPlan(purity, params.enableMethylXgb);
    const bool highPurity = refinementPlan.convertNonGermlineToSomatic;
    const bool runMethylXgb = refinementPlan.runMethylXgb;
    if(runMethylXgb){
        std::cerr << "run embedded methyl XGBoost refinement ... ";
        std::vector<MethylXgbApplySummary> methylXgbSummaries(chrName.size());
        #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
        for(int chrIdx = 0; chrIdx < static_cast<int>(chrName.size()); chrIdx++){
            ChrInfo &chrInfo = chrInfoMap[chrName[chrIdx]];
            if(chrInfo.vGraph == nullptr) {
                continue;
            }
            methylXgbSummaries[chrIdx] = chrInfo.vGraph->refineSomaticWithMethylXgb();
        }

        MethylXgbApplySummary methylXgbSummary;
        for(const auto &summary : methylXgbSummaries){
            methylXgbSummary.applied += summary.applied;
            methylXgbSummary.somatic += summary.somatic;
            methylXgbSummary.nonSomatic += summary.nonSomatic;
        }
        std::cerr << methylXgbSummary.applied << " predictions, "
                  << methylXgbSummary.somatic << " somatic, "
                  << methylXgbSummary.nonSomatic << " non-somatic\n";
    }
    else if(params.enableMethylXgb){
        std::cerr << "skip methyl XGBoost refinement: purity " << purity
                  << " > " << somatic_refinement::kMethylXgbMaxPurity << "\n";
    }
    if(highPurity){
        std::cerr << "convert non-PON variants to somatic for high-purity sample" << std::endl;
    }
    if(refinementPlan.rerunPhasing){
        std::cerr << "second round phasing, ";
    }
    std::cerr << "export phasing result" << std::endl;

    #pragma omp parallel for schedule(dynamic) num_threads(params.numThreads)
    for(std::vector<std::string>::iterator chrIter = chrName.begin(); chrIter != chrName.end() ; chrIter++ ){
        std::time_t chrbegin = time(NULL);
        ChrInfo &chrInfo = chrInfoMap[*chrIter];
        if(chrInfo.vGraph == nullptr)continue;

        VairiantGraph *vGraph = chrInfo.vGraph;
        if(runMethylXgb){
            // reset phasing result
            chrInfo.posPhasingResult = PosPhasingResult();
            // run main algorithm after methyl XGBoost somatic refinement
            vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, nullptr);
        }
        else if(highPurity){
            // convert non-pon variants to somatic variants
            vGraph->convertNonGermlineToSomatic();
            // reset phasing result
            chrInfo.posPhasingResult = PosPhasingResult();
            // run main algorithm
            vGraph->phasingProcess(chrInfo.posPhasingResult, chrInfo.LOHSegments, nullptr);
        }
        // export phasing result
        vGraph->exportPhasingResult(chrInfo.posPhasingResult, chrInfo.LOHSegments);
        // generate dot file
        if(params.generateDot){
            vGraph->writingDotFile((*chrIter));
        }

        // release the memory used by the object.
        vGraph->destroy();
        delete vGraph;

        std::cerr<< "(" << (*chrIter) << "," << difftime(time(NULL), chrbegin) << "s)";
    }
    hts_tpool_destroy(threadPool.pool);

    // Transfer phasing results from chrInfoMap to chrPhasingResult
    ChrPhasingResult chrPhasingResult;
    for (const auto& chrInfo : chrInfoMap) {
        chrPhasingResult[chrInfo.first] = chrInfo.second.posPhasingResult;
    }

    std::cerr<< "\nparsing total:  " << difftime(time(NULL), begin) << "s\n";

    // write result to file
    GenomicWriter genomicWriter(params.resultPrefix, chrName, chrInfoMap);
    genomicWriter.measureTime("LOH", params.outputLOH, [&]() { genomicWriter.writeLOH(); });
    genomicWriter.measureTime("SGE", params.outputSGE, [&]() { genomicWriter.writeSGE(); });
    genomicWriter.measureTime("LGE", params.outputLGE, [&]() { genomicWriter.writeLGE(); });
    genomicWriter.measureTime("GE", params.outputGE, [&]() { genomicWriter.writeAllEvents(); });
    genomicWriter.measureTime("SNP", true, [&]() { snpFile.writeResult(chrPhasingResult, purity); });
    genomicWriter.measureTime("SV", params.svFile != "", [&]() { svFile.writeResult(chrPhasingResult, purity); });
    genomicWriter.measureTime("MOD", params.modFile != "", [&]() { modFile.writeResult(chrPhasingResult, purity); });

    std::cerr<< "\ntotal process: " << difftime(time(NULL), processBegin) << "s\n";

    return;
};

PhasingProcess::~PhasingProcess(){
};

