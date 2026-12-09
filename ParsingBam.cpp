#include "ParsingBam.h"
#include "SomaticRefinementPolicy.h"

#include <cctype>
#include <limits>
#include <string.h>
#include <sstream>
#include <vector>


// vcf parser modify from 
// http://wresch.github.io/2014/11/18/process-vcf-file-with-htslib.html
// bam parser modify from 
// https://github.com/whatshap/whatshap/blob/9882248c722b1020321fea6e9491c1cc5b75354b/whatshap/variants.py


// FASTA
FastaParser::FastaParser(std::string fastaFile,  std::vector<std::string> chrName, std::vector<int> last_pos, int numThreads):
    fastaFile(fastaFile),
    chrName(chrName),
    last_pos(last_pos)
{
    // init map
    for(std::vector<std::string>::iterator iter = chrName.begin() ; iter != chrName.end() ; iter++){
        chrLength.insert(std::make_pair( (*iter) , 0));
        chrString.insert(std::make_pair( (*iter) , ""));
    }

    // load reference index
    faidx_t *fai = NULL;
    fai = fai_load(fastaFile.c_str());
    
    // Fetch the chromosome sequences in parallel. Each fetch is independent:
    // it opens its own faidx handle (faidx_t is not shared between threads)
    // and makes exactly the same faidx_fetch_seq call as the serial loop
    // below, storing the returned buffer and length by chromosome index.
    // Everything else (messages, map updates, string copies, frees) stays in
    // the serial loop, in the original chromosome order.
    // The parallel fetch is used only when every chromosome that will be
    // fetched is in the index (faidx_has_seq is the same silent lookup that
    // faidx_fetch_seq starts with); otherwise the serial loop fetches them all
    // itself, so a missing name is reported and fails where it did before.
    // htslib logging is off while the workers run; a chromosome whose worker
    // could not load the index or fetch is fetched again by the serial loop
    // with the main handle, which reports any error at its original position.
    std::vector<char*> fetchedSeq(chrName.size(), NULL);
    std::vector<int> fetchedLen(chrName.size(), 0);
    std::vector<char> fetchFailed(chrName.size(), 0);
    bool prefetched = (fai != NULL && numThreads > 1 && last_pos.size() == chrName.size());
    for(int index = 0 ; prefetched && index < (int)chrName.size() ; index++){
        if( last_pos[index] != -1 && !faidx_has_seq(fai, chrName[index].c_str()) ){
            prefetched = false;
        }
    }
    if( prefetched ){
        const enum htsLogLevel savedLogLevel = hts_get_log_level();
        hts_set_log_level(HTS_LOG_OFF);
        #pragma omp parallel for schedule(dynamic,1) num_threads(numThreads)
        for(int index = 0 ; index < (int)chrName.size() ; index++){
            if( last_pos.at(index) == -1){
                continue;
            }
            faidx_t *threadFai = fai_load(fastaFile.c_str());
            if( threadFai == NULL ){
                fetchFailed[index] = 1;
                continue;
            }
            int ref_len = 0;
            fetchedSeq[index] = faidx_fetch_seq(threadFai , chrName[index].c_str() , 0 , last_pos.at(index)+5 , &ref_len);
            fetchedLen[index] = ref_len;
            if( fetchedSeq[index] == NULL ){
                fetchFailed[index] = 1;
            }
            fai_destroy(threadFai);
        }
        hts_set_log_level(savedLogLevel);
    }

    // iterating all chr
    for(std::vector<std::string>::iterator iter = chrName.begin() ; iter != chrName.end() ; iter++){
        
        int index = iter - chrName.begin();
        
        // Do not extract references without SNP coverage.
        if( last_pos.at(index) == -1){
            chrString[(*iter)]="";
            continue;
        }
        
        // ref_len is a return value that is length of retrun string
        int ref_len = 0;

        // read file
        char *seq_ptr;
        if( prefetched && !fetchFailed[index] ){
            seq_ptr = fetchedSeq[index];
            ref_len = fetchedLen[index];
        }
        else{
            seq_ptr = faidx_fetch_seq(fai , (*iter).c_str() , 0 , last_pos.at(index)+5 , &ref_len);
        }
        if(seq_ptr == NULL){
            std::cerr<<"ERROR: " << (*iter) << " not found in reference " << fastaFile << "\n";
            exit(1);
        }
        if(ref_len == 0){
            std::cout<<"nothing in reference file \n";
        }
        chrLength[(*iter)] = ref_len;

        // update map
        chrString[(*iter)] = std::string(seq_ptr);
        free(seq_ptr);
    }
    fai_destroy(fai);
}

FastaParser::~FastaParser(){
 
}

FormatSample::FormatSample(std::vector<std::string> &fields) : fields(fields) {}

int FormatSample::findFlagColon(const int flagStart) {
    int flagColon = 0;
    for (int i = 0; i < flagStart; ++i) {
        if (fields[FORMAT][i] == ':') flagColon++;
    }
    return flagColon;
}

int FormatSample::findValueStart(const int flagStart) {
    int flagColon = findFlagColon(flagStart);
    int currentColon = 0;
    int valueStart = 0;
    for (unsigned int i = 0; i < fields[SAMPLE].length(); ++i) {
        if (currentColon >= flagColon) break;
        if (fields[SAMPLE][i] == ':') currentColon++;
        valueStart++;
    }
    return valueStart;
}

void FormatSample::eraseColon(const Fields field, const int modifyStart) {
    auto endPos = fields[field].find(":", modifyStart + 1);
    if (endPos != std::string::npos) {
        fields[field].erase(modifyStart, endPos - modifyStart + 1);
    } else {
        fields[field].erase(modifyStart - 1, fields[field].length() - modifyStart + 1);
    }
}

void FormatSample::resetGTValue(int modifyStart) {
    if (fields[SAMPLE][modifyStart + 1] == '|') {
        char &firstChar = fields[SAMPLE][modifyStart];
        char &secondChar = fields[SAMPLE][modifyStart + 2];

        if ((firstChar == '0' && secondChar == '.') || (firstChar == '.' && secondChar == '0')) {
            firstChar = '0';
            secondChar = '1';
        } else if ((firstChar == '1' && secondChar == '.') || (firstChar == '.' && secondChar == '1')) {
            firstChar = '1';
            secondChar = '1';
        } else if (firstChar > secondChar) {
            std::swap(firstChar, secondChar);
        }
        fields[SAMPLE][modifyStart + 1] = '/';
    }
}

void FormatSample::addValues(const std::string &flag, const std::string &value) {
    fields[FORMAT] += ":" + flag;
    fields[SAMPLE] += ":" + value;
}

void FormatSample::setGTValue(int modifyStart, const std::string &value) {
    fields[SAMPLE][modifyStart] = value[0];
    fields[SAMPLE][modifyStart+1] = value[1];
    fields[SAMPLE][modifyStart+2] = value[2];
}

int FormatSample::getValueStart(const std::string& flag){
    auto flagStart = fields[FORMAT].find(flag);
    if (flagStart != std::string::npos) {
        int valueStart = findValueStart(flagStart);
        return valueStart;
    }
    return -1;
}

std::string FormatSample::getValue(const std::string& flag){
    auto flagStart = fields[FORMAT].find(flag);
    if (flagStart != std::string::npos) {
        int valueStart = findValueStart(flagStart);
        auto endPos = fields[SAMPLE].find(":", valueStart + 1);
        std::string value;
        if (endPos != std::string::npos) {
            value = fields[SAMPLE].substr(valueStart, endPos - valueStart);
        } else {
            value = fields[SAMPLE].substr(valueStart, fields[SAMPLE].length() - valueStart);
        }
        return value;
    }
    return "";
}

void FormatSample::eraseFormatSample(const std::string &flag) {
    auto flagStart = fields[FORMAT].find(flag);
    if (flagStart != std::string::npos) {
        int valueStart = findValueStart(flagStart);
        if (flag != "GT") {
            eraseColon(FORMAT, flagStart);
            eraseColon(SAMPLE, valueStart);
        } else {
            resetGTValue(valueStart);
        }
    }
}

void FormatSample::addFlagAndValue(const std::string &flagBase, const int inValue, const std::string &flagAdd) {
    std::string value = inValue > 0 ? std::to_string(inValue + 1) : ".";
    addValues(flagBase + flagAdd, value);
}

void FormatSample::setGTFlagAndValue(const std::string &flagBase, const std::string &value, const std::string &flagAdd) {
    const std::string mergeFlag = flagBase + flagAdd;
    auto flagStart = fields[FORMAT].find(mergeFlag);
    if (flagStart != std::string::npos) {
        int valueStart = findValueStart(flagStart);
        if (value != "") {
            setGTValue(valueStart, value);
        }
        // else {
        //     resetGTValue(valueStart);
        // }
    } else {
        if (value != "") {
            addValues(mergeFlag, value);
        } else {
            addValues(mergeFlag, "./.");
        }
    }
}

BaseVairantParser::BaseVairantParser() : commandLine(false), hasLPNonSomaticFilter(false), hasLPPONFilter(false) {}

BaseVairantParser::~BaseVairantParser(){}

bool BaseVairantParser::isPON(const std::string &chr, int pos, const std::vector<std::string> &fields) const {
    (void)chr; (void)pos; (void)fields;
    return false;
}

void BaseVairantParser::compressParser(std::string &variantFile){
    gzFile file = gzopen(variantFile.c_str(), "rb");
    if(variantFile=="")
        return;
    if(!file){
        std::cout<< "Fail to open vcf: " << variantFile << "\n";
    }
    else{  
        int buffer_size = 1048576; // 1M
        char* buffer = (char*) malloc(buffer_size);
        if(!buffer){
            std::cerr<<"Failed to allocate buffer\n";
            exit(EXIT_FAILURE);
        }
        char* offset = buffer;
            
        while(true) {
            int len = buffer_size - (offset - buffer);
            if (len == 0){
                buffer_size *= 2; // Double the buffer size
                char* new_buffer = (char*) realloc(buffer, buffer_size);
                if(!new_buffer){
                    std::cerr<<"Failed to allocate buffer\n";
                    free(buffer);
                    exit(EXIT_FAILURE);
                }
                buffer = new_buffer;
                offset = buffer + buffer_size / 2; // Update the offset pointer to the end of the old buffer
                len = buffer_size - (offset - buffer);
            }

            len = gzread(file, offset, len);
            if (len == 0) break;    
            if (len <  0){ 
                int err;
                fprintf (stderr, "Error: %s.\n", gzerror(file, &err));
                exit(EXIT_FAILURE);
            }

            char* cur = buffer;
            char* end = offset+len;
            for (char* eol; (cur<end) && (eol = std::find(cur, end, '\n')) < end; cur = eol + 1)
            {
                std::string input = std::string(cur, eol);
                parserProcess(input);
            }
            // any trailing data in [eol, end) now is a partial line
            offset = std::copy(cur, end, buffer);
        }
        gzclose (file);
        free(buffer);
    }    
}

void BaseVairantParser::unCompressParser(std::string &variantFile){
    std::ifstream originVcf(variantFile);
    if(variantFile=="")
        return;
    if(!originVcf.is_open()){
        std::cout<< "Fail to open vcf: " << variantFile << "\n";
        exit(1);
    }
    else{
        std::string input;
        while(std::getline(originVcf, input)){
            parserProcess(input);
        }
    }
}

void BaseVairantParser::compressInput(std::string variantFile, std::string resultFile, ChrPhasingResult &chrPhasingResult){
    
    gzFile file = gzopen(variantFile.c_str(), "rb");
    std::ofstream resultVcf(resultFile);
    
    if(!resultVcf.is_open()){
        std::cout<< "Fail to open write file: " << resultFile << "\n";
    }
    else if(!file){
        std::cout<< "Fail to open vcf: " << variantFile << "\n";
    }
    else{
        int buffer_size = 1048576; // 1M
        char* buffer = (char*) malloc(buffer_size);
        if(!buffer){
            std::cerr<<"Failed to allocate buffer\n";
            exit(EXIT_FAILURE);
        }
        char* offset = buffer;
            
        while(true) {
            int len = buffer_size - (offset - buffer);
            if (len == 0){
                buffer_size *= 2; // Double the buffer size
                char* new_buffer = (char*) realloc(buffer, buffer_size);
                if(!new_buffer){
                    std::cerr<<"Failed to allocate buffer\n";
                    free(buffer);
                    exit(EXIT_FAILURE);
                }
                buffer = new_buffer;
                offset = buffer + buffer_size / 2; // Update the offset pointer to the end of the old buffer
                len = buffer_size - (offset - buffer);
            }

            len = gzread(file, offset, len);
            if (len == 0) break;    
            if (len <  0){ 
                int err;
                fprintf (stderr, "Error: %s.\n", gzerror(file, &err));
                exit(EXIT_FAILURE);
            }

            char* cur = buffer;
            char* end = offset+len;
            for (char* eol; (cur<end) && (eol = std::find(cur, end, '\n')) < end; cur = eol + 1)
            {
                std::string input = std::string(cur, eol);
                //parserProcess(input);
                writeLine(input, resultVcf, chrPhasingResult);
            }
            // any trailing data in [eol, end) now is a partial line
            offset = std::copy(cur, end, buffer);
        }
        gzclose (file);
        free(buffer);
    }
}

void BaseVairantParser::unCompressInput(std::string variantFile, std::string resultFile, ChrPhasingResult &chrPhasingResult){
    std::ifstream originVcf(variantFile);
    std::ofstream resultVcf(resultFile);
    
    if(!resultVcf.is_open()){
        std::cout<< "Fail to open write file: " << resultFile << "\n";
    }
    else if(!originVcf.is_open()){
        std::cout<< "Fail to open vcf: " << variantFile << "\n";
    }
    else{
        std::string input;
        while(! originVcf.eof() ){
            std::getline(originVcf, input);
            if( input != "" ){
                writeLine(input, resultVcf, chrPhasingResult);
            }
        }
    }
}

// Split on the characters the classic "C" locale classifies as space (' ', \t, \n, \v, \f, \r),
// skipping runs of them: the tokens std::istream_iterator<std::string> yields from an istringstream
// under the default global locale (the program never changes it). Reuses the strings already in out.
static void splitOnClassicSpace(const std::string &input, std::vector<std::string> &out){
    const char *p = input.data();
    const char *end = p + input.size();
    size_t n = 0;
    auto isSpace = [](char c){ return c == ' ' || c == '\t' || c == '\n' || c == '\v' || c == '\f' || c == '\r'; };
    while( true ){
        while( p < end && isSpace(*p) ) ++p;
        if( p == end ) break;
        const char *q = p;
        while( q < end && !isSpace(*q) ) ++q;
        if( n < out.size() ) out[n].assign(p, q - p);
        else out.emplace_back(p, q - p);
        ++n;
        p = q;
    }
    out.resize(n);
}

void BaseVairantParser::writeLine(std::string &input, std::ofstream &resultVcf, ChrPhasingResult &chrPhasingResult){
    // header
    if( input.substr(0, 2) == "##" ){
        // avoid double definition
        for (auto formatDef = formatDefs.begin(); formatDef != formatDefs.end(); ++formatDef){
            if (formatDef->is_present) {
                continue;
            }
            std::string format_string = "##FORMAT=<ID=" + formatDef->id + ",";
            if( input.substr(0, 16) == format_string ){
                formatDef->is_present = true;
            }
        }
        // detect existing LP_nonSomatic and LP_PON FILTER definition in header
        if (input.rfind("##FILTER=<ID=LP_nonSomatic", 0) == 0) {
            hasLPNonSomaticFilter = true;
        }
        if (input.rfind("##FILTER=<ID=LP_PON", 0) == 0) {
            hasLPPONFilter = true;
        }
        resultVcf << input << "\n";
    }
    else if ( input.substr(0, 6) == "#CHROM" || input.substr(0, 6) == "#chrom" ){
        // format line 
        if( commandLine == false ){
            for (auto formatDef = formatDefs.begin(); formatDef != formatDefs.end(); ++formatDef){
                if (formatDef->is_present == false){
                    resultVcf<< "##FORMAT=<ID=" + formatDef->id + ",Number=" + formatDef->number + ",Type=" + formatDef->type + ",Description=\"" + formatDef->description + "\">\n";
                }
            }
            resultVcf << "##longphaseVersion=" << params->version << "\n";
            resultVcf << "##commandline=\"" << params->command << "\"\n";
            resultVcf << "##tumor_purity=" << purity << "\n";
            // inject LP_nonSomatic and LP_PON FILTER definition if enabled and missing in header
            if (!params->disableRefineSomatic && !hasLPNonSomaticFilter){
                resultVcf << "##FILTER=<ID=LP_nonSomatic,Description=\"Non-somatic variant tagged by longphase-to\">\n";
            }
            if (!params->disableRefineSomatic && !hasLPPONFilter){
                resultVcf << "##FILTER=<ID=LP_PON,Description=\"PON variant tagged by longphase-to\">\n";
            }
            commandLine = true;
        }
        resultVcf << input << "\n";
    }
    else{
        // same tokens as std::istream_iterator<std::string> on an istringstream (classic-locale
        // whitespace), written into a vector reused across lines
        splitOnClassicSpace(input, writeFields);
        // A line with fewer than SAMPLE+1 fields is indexed past its end below, as in the original
        // code. Such a line gets a vector built for it alone, grown one element at a time like the
        // original istream_iterator construction (same size and capacity), instead of the reused one.
        std::vector<std::string> shortFields;
        const bool shortLine = writeFields.size() <= static_cast<size_t>(SAMPLE);
        if( shortLine ){
            for(size_t i = 0; i < writeFields.size(); ++i){
                shortFields.emplace_back(std::move(writeFields[i]));
            }
        }
        std::vector<std::string> &fields = shortLine ? shortFields : writeFields;
        if( fields.size() == 0 )
            return;
        FormatSample formatSample(fields);

        // if flag already exist, reset flag info
        for (auto formatDef = formatDefs.begin(); formatDef != formatDefs.end(); ++formatDef){
            if (formatDef->is_present == true){
                formatSample.eraseFormatSample(formatDef->id);
            }
        }

        int pos = std::stoi(fields[POS]) - 1;
        const auto& posPhasingResult = chrPhasingResult[fields[CHROM]];
        const auto& posPhasingResultIter = posPhasingResult.find(pos);
        size_t phasedCount = 0;
        std::vector<std::string>::const_iterator haplotypeIter;
        const PhasingResult* phasingResultPtr = nullptr;
        // check exists in PhasingResult and the type is from the parser
        if(posPhasingResultIter != posPhasingResult.end() && checkType(posPhasingResultIter->second.type)){
            phasingResultPtr = &posPhasingResultIter->second;
            phasedCount = phasingResultPtr->genotype.size();
            haplotypeIter = phasingResultPtr->genotype.begin();
        }

        // refine FILTER field based on PON and somatic status if not disabled
        if (!params->disableRefineSomatic) {
            bool isSomatic = (phasingResultPtr != nullptr && phasingResultPtr->somatic);
            const std::string &chr = fields[CHROM];
            int pos = std::stoi(fields[POS]) - 1;
            std::string &filterField = fields[FILTER];
            if (isPON(chr, pos, fields)) {
                filterField = "LP_PON";
            } else if (isSomatic) {
                filterField = "PASS";
            } else {
                filterField = "LP_nonSomatic";
            }
        }

        for(size_t i = 0; i < PHASING_RESULT_SIZE; ++i) {
            std::string suffix = (i > 0) ? std::to_string(i + 1) : "";
            // this pos has been phased
            if (phasingResultPtr && i < phasedCount) {
                formatSample.setGTFlagAndValue("GT", *haplotypeIter++, suffix);
                formatSample.addFlagAndValue("PS", phasingResultPtr->phaseSet[i], suffix);
            }
            // this pos has not been phased
            else{
                formatSample.setGTFlagAndValue("GT", "", suffix);
                formatSample.addFlagAndValue("PS", -1, suffix);
            }
        }

        // build the whole line, then hand it to the stream once (same bytes, same order)
        std::string &outLine = writeLineBuf;
        outLine.clear();
        for(std::vector<std::string>::iterator fieldIter = fields.begin(); fieldIter != fields.end(); ++fieldIter){
            if( fieldIter != fields.begin() )
                outLine.push_back('\t');
            outLine.append(*fieldIter);
        }
        outLine.push_back('\n');
        resultVcf.write(outLine.data(), outLine.size());
    }
}

bool SnpParser::checkType(const VariantType type) const {
    if(type == SNP|| type == INDEL || type == DANGER_INDEL){
        return true;
    }
    return false;
}
bool SnpParser::isPON(const std::string &chr, int pos, const std::vector<std::string> &fields) const {
    // Prefer map-based PON knowledge
    if (chrVariant != nullptr) {
        auto chrIt = chrVariant->find(chr);
        if (chrIt != chrVariant->end()) {
            auto posIt = chrIt->second.find(pos);
            if (posIt != chrIt->second.end()) {
                if (posIt->second.originType == PON) return true;
            }
        }
    }
    return false;
}
bool SVParser::checkType(const VariantType type) const {
    if(type == SV){
        return true;
    }
    return false;
}
bool METHParser::checkType(const VariantType type) const {
    if(type == MOD_FORWARD_STRAND || type == MOD_REVERSE_STRAND){
        return true;
    }
    return false;
}

// SNP
SnpParser::SnpParser(PhasingParameters &in_params){

    chrVariant = new std::map<std::string, std::map<int, RefAlt> >;
    
    params = &in_params;
    parserIndel = params->phaseIndel;
    // open vcf file
    htsFile * inf = bcf_open(params->snpFile.c_str(), "r");
    // read header
    bcf_hdr_t *hdr = bcf_hdr_read(inf);
    // counters
    int nseq = 0;
    // report names of all the sequences in the VCF file
    const char **seqnames = NULL;
    // chromosome idx and name
    seqnames = bcf_hdr_seqnames(hdr, &nseq);
    // store chromosome
    for (int i = 0; i < nseq; i++) {
        // bcf_hdr_id2name is another way to get the name of a sequence
        chrName.push_back(seqnames[i]);
    }
    // set all sample string
    std::string allSmples = "-";
    // limit the VCF data to the sample name passed in
    int is_file = bcf_hdr_set_samples(hdr, allSmples.c_str(), 0);
    if( is_file != 0 ){
        std::cout << "error or a positive integer if the list contains samples not present in the VCF header\n";
    }

    // deepvariant use VAF
    // clair3 use AF
    const char* vafTagName = "AF";
    int tag_id = bcf_hdr_id2int(hdr, BCF_DT_ID, vafTagName);
    if (!bcf_hdr_idinfo_exists(hdr, BCF_HL_FMT, tag_id)) {
        vafTagName = "VAF";
    }

    // struct for storing each record
    bcf1_t *rec = bcf_init();

    while (bcf_read(inf, hdr, rec) == 0) {
        // snp or indel
        bool is_snp = bcf_is_snp(rec);
        if (is_snp || parserIndel) {
            if (rec->n_allele > 2) {
                continue;
            }

            bcf_unpack(rec, BCF_UN_FLT);
            int n_filters = rec->d.n_flt;
            int *filters = rec->d.flt;
            VariantOriginType originType = ORIGIN_UNDEFINED;
            for (int i = 0; i < n_filters; ++i) {
                const char* filter_str = bcf_hdr_int2id(hdr, BCF_DT_ID, filters[i]);
                if (strcmp(filter_str, "PASS") == 0) {
                    originType = SOMATIC;
                    break;
                } else if (strcmp(filter_str, "PON") == 0 || strcmp(filter_str, "NonSomatic") == 0) {
                    originType = (!params->disablePonTag) ? PON : GERMLINE;
                    break;
                } else if (strcmp(filter_str, "GERMLINE") == 0) {
                    originType = PON;
                    break;
                }
            }
            if (originType == ORIGIN_UNDEFINED && params->caller != DEEPSOMATIC_TO){
                originType = GERMLINE;
            }
            if (originType == ORIGIN_UNDEFINED) {
                continue;
            }
            VariantGenotype parserType = GENOTYPE_UNDEFINED;
            int variantPos = rec->pos;
            float vaf = getVAF(hdr, rec, vafTagName, variantPos);
            if (params->caller == DEEPSOMATIC_TO) {
                parserType = vaf <= 0.95 ? HET : HOM;
            } else {
                parserType = confirmRequiredGT(hdr, rec, "GT", variantPos);
            }
            if ( parserType != GENOTYPE_UNDEFINED ) {
                RefAlt tmp;
                tmp.Ref = rec->d.allele[0];
                tmp.Alt = rec->d.allele[1];
                tmp.homozygous = parserType;
                tmp.vaf = vaf;
                tmp.originType = originType;
                // get chromosome string
                const char* chr = seqnames[rec->rid];
                // record
                (*chrVariant)[chr][variantPos] = tmp;
            }
        }
    }
    bcf_destroy(rec);
    bcf_hdr_destroy(hdr);
    bcf_close(inf);
    free(seqnames);
}

SnpParser::SnpParser(const std::string &ponFile, const std::string &strictPonFile, bool parserIndel) 
    : chrVariant(new std::map<std::string, std::map<int, RefAlt>>()), parserIndel(parserIndel) {
    auto ponFiles = splitString(ponFile);
    auto strictPonFiles = splitString(strictPonFile);
    auto processFile = [this](std::string &file) {
        if (file.find(".gz") != std::string::npos) {
            this->compressParser(file);
        } else if (file.find(".vcf") != std::string::npos) {
            this->unCompressParser(file);
        }
    };
    parserAllele = false;
    for (auto &file : ponFiles) {
        processFile(file);
    }
    parserAllele = true;
    for (auto &file : strictPonFiles) {
        processFile(file);
    }
}

SnpParser::~SnpParser(){
    delete chrVariant;
}

void SnpParser::setGermline(const std::string &ponFile, const std::string &strictPonFile){
    useGermlineParser = true;
    auto ponFiles = splitString(ponFile);
    auto strictPonFiles = splitString(strictPonFile);
    auto processFile = [this](std::string &file) {
        if (file.find(".gz") != std::string::npos) {
            this->compressParser(file);
        } else if (file.find(".vcf") != std::string::npos) {
            this->unCompressParser(file);
        }
    };
    parserAllele = false;
    for (auto &file : ponFiles) {
        processFile(file);
    }
    parserAllele = true;
    for (auto &file : strictPonFiles) {
        processFile(file);
    }
}

std::map<int, RefAlt>* SnpParser::getVariants(std::string chrName){
    std::map<std::string, std::map<int, RefAlt> >::iterator chrIter = chrVariant->find(chrName);
    
    if( chrIter != chrVariant->end() ){
        return &(chrIter->second);
    }
    return nullptr;
}

std::map<int, RefAlt>* SnpParser::getVariants_markindel(std::string chrName, const std::string &ref){
    std::map<std::string, std::map<int, RefAlt> >::iterator chrIter = chrVariant->find(chrName);

    //Mark the indel which lies in the tandem repeat
    if (chrIter != chrVariant->end()) {
        // Accessing the inner map using chrIter->second and iterating over it
        for ( auto innerIter = chrIter->second.begin(); innerIter != chrIter->second.end(); innerIter++ ) {
            int variant_pos = innerIter->first;      // Accessing the variant_pos of the inner map
            RefAlt variant_info = innerIter->second; // Accessing the variant_info of the inner map
            int ref_pos = variant_pos ;
	        bool danger = false ;

            std::string repeat = ref.substr(ref_pos + 1, 2) ; // get the 2 words string in the reference which behind the indel position
            int i = 0 ;
	        //check if there has 2 words tandem repeat in the reference
            while ( i < 5 && (variant_info.Ref.length()>1 ||variant_info.Alt.length()>1) /*&& repeat[0]!=repeat[1]*/ ) {
                if ( repeat[0] != ref[ref_pos+1] || repeat[1] != ref[ref_pos+2] ) {
                    break ;
                }

                ref_pos = ref_pos + 2 ;
                i++ ;
            }

	    // set the dnager to true if the repeat word repeats at least five times
	    if ( i == 5 ) danger = true ;

            innerIter->second.is_danger = danger ;

        }
        return &(chrIter->second);
    }
    return nullptr;
}

std::vector<std::string> SnpParser::getChrVec(){
    return chrName;
}

/*bool SnpParser::findChromosome(std::string chrName){
    std::map<std::string, std::map< int, RefAlt > >::iterator chrVariantIter = chrVariant->find(chrName);
    // this chromosome not exist in this file. 
    if(chrVariantIter == chrVariant->end())
        return false;
    return true;
}*/

int SnpParser::getLastSNP(std::string chrName){
    std::map<std::string, std::map< int, RefAlt > >::iterator chrVariantIter = chrVariant->find(chrName);
    // this chromosome not exist in this file. 
    if(chrVariantIter == chrVariant->end())
        return -1;
    // get last SNP
    std::map< int, RefAlt >::reverse_iterator lastVariantIter = (*chrVariantIter).second.rbegin();
    // there are no SNPs on this chromosome
    if(lastVariantIter == (*chrVariantIter).second.rend())
        return -1;
    return (*lastVariantIter).first;
}

void SnpParser::writeResult(ChrPhasingResult &chrPhasingResult, double purity){
    this->purity = purity;

    if( params->snpFile.find("gz") != std::string::npos ){
        // .vcf.gz 
        compressInput(params->snpFile, params->resultPrefix+".vcf", chrPhasingResult);
    }
    else if( params->snpFile.find("vcf") != std::string::npos ){
        // .vcf
        unCompressInput(params->snpFile, params->resultPrefix+".vcf", chrPhasingResult);
    }
    return;
}

void SnpParser::parserProcess(std::string &input){
    if (useGermlineParser) {
        parserProcessGermline(input);
    } else {
        parserProcessOriginal(input);
    }
}

void SnpParser::parserProcessGermline(std::string &input){
    const char* ptr = input.c_str();
    size_t inputSize = input.size();

    // skip lines that are a header, identified by the '##' prefix
    if (inputSize >= 2 && ptr[0] == '#' && ptr[1] == '#') {
        return;
    }
    // skip header line containing column names: #CHROM POS ID REF ALT
    if (inputSize >= 1 && ptr[0] == '#') {
        std::istringstream iss(input);
        std::vector<std::string> fields((std::istream_iterator<std::string>(iss)),std::istream_iterator<std::string>());
        validateHeader(fields);
        return;
    }

    // declare an array to store fields and split the input line into fields
    // `std::array` is faster for fixed-size data, while `std::vector` is more flexible for dynamic data.
    std::array<std::string, 5> fields = splitFieldsToArray(ptr, inputSize);
    // std::vector<std::string> fields = splitFieldsToVector(ptr, inputSize);
    std::string chr = fields[CHROM];
    // vcf 1-based(htslib parser 0-based), bam 0-based, so we need to minus 1
    int pos = strToInt(fields[POS]) - 1;

    auto& chrIter = (*chrVariant)[chr];
    auto posIter = chrIter.find(pos);
    // if the position does not exist or the variant is already marked as pon, skip
    if (posIter == chrIter.end() || posIter->second.originType == PON) {
        return;
    }
    RefAlt* variant = &posIter->second;
    // if allele comparison is ignored
    if (!parserAllele) {
        variant->originType = PON;
        return;
    }
    // chrVariant will not store variants with multiple alleles, 
    // so there is no handling for multiple alleles here.
    auto germlineAlts = splitString(fields[ALT]);
    // if multiple ALT alleles are present, check if any pon allele match the variant allele
    for (const auto & germlineAlt : germlineAlts) {
        if (variant->Alt == germlineAlt) {
            variant->originType = PON;
            return;
        }
    }
}

void SnpParser::parserProcessOriginal(std::string &input){
    const char* ptr = input.c_str();
    size_t inputSize = input.size();

    // skip lines that are a header, identified by the '##' prefix
    if (inputSize >= 2 && ptr[0] == '#' && ptr[1] == '#') {
        return;
    }
    // skip header line containing column names: #CHROM POS ID REF ALT
    if (inputSize >= 1 && ptr[0] == '#') {
        std::istringstream iss(input);
        std::vector<std::string> fields((std::istream_iterator<std::string>(iss)),std::istream_iterator<std::string>());
        validateHeader(fields);
        return;
    }

    // declare an array to store fields and split the input line into fields
    // `std::array` is faster for fixed-size data, while `std::vector` is more flexible for dynamic data.
    std::array<std::string, 5> fields = splitFieldsToArray(ptr, inputSize);
    // std::vector<std::string> fields = splitFieldsToVector(ptr, inputSize);
    RefAlt variant;

    if (!parserIndel) {
        size_t refLength = fields[REF].length();
        auto germlineAlts = splitString(fields[ALT]);
        for (const auto &germlineAlt : germlineAlts) {
            if (germlineAlt.length() == refLength) {
                if (!variant.Alt.empty()) {
                    variant.Alt.push_back(',');
                }
                variant.Alt.append(germlineAlt);
            }
        }
        if (variant.Alt.empty()) {
            return;
        }
    }
    else {
        variant.Alt = fields[ALT];
    }
    // if allele comparison is ignored
    if (!parserAllele) {
        variant.Alt = ".";
    }

    std::string chr = fields[CHROM];
    // vcf 1-based(htslib parser 0-based), bam 0-based, so we need to minus 1
    int pos = strToInt(fields[POS]) - 1;
    variant.Ref = fields[REF];

    auto& chrIter = (*chrVariant)[chr];
    auto posIter = chrIter.find(pos);
    if (posIter == chrIter.end()) {
        chrIter.insert({pos, variant});
    } else {
        if(posIter->second.Alt == variant.Alt || posIter->second.Alt == "."){
            return;
        }
        if (variant.Alt == ".") {
            posIter->second.Alt = ".";
            return;
        }
        auto existingAlts = splitString(posIter->second.Alt);
        auto newAlts = splitString(variant.Alt);
        for (const auto &alt : newAlts) {
            if (std::find(existingAlts.begin(), existingAlts.end(), alt) == existingAlts.end()) {
                posIter->second.Alt += "," + alt;
            }
        }
    }
}

void SnpParser::fetchAndValidateTag(const int checkTag, const char *tag, hts_pos_t pos){
    if(checkTag < 0){
        std::cerr<< "pos " << pos << " missing " << tag <<" value" << "\n";
        exit(1);
    }
}

VariantGenotype SnpParser::confirmRequiredGT(const bcf_hdr_t *hdr, bcf1_t *line, const char *tag, hts_pos_t pos){
    VariantGenotype result = GENOTYPE_UNDEFINED;
    int ngt_arr = 0;
    int *gt = NULL;
    int checkTag = bcf_get_format_int32(hdr, line, tag, &gt, &ngt_arr);
    fetchAndValidateTag(checkTag, tag, pos);
    
    // heterozygous SNP
    if ((gt[0] == 2 && gt[1] == 4) || (gt[0] == 4 && gt[1] == 2) || // 0/1, 1/0
        (gt[0] == 2 && gt[1] == 5) || (gt[0] == 4 && gt[1] == 3) || // 0|1, 1|0
        (gt[0] == 2 && gt[1] == 3)) { // 0|0
        result = HET;
    }
    // homozygous SNP
    else if ((gt[0] == 4 && gt[1] == 4) || // 1/1
             (gt[0] == 4 && gt[1] == 5) || // 1|1
             (gt[0] == 0 && gt[1] == 5) || (gt[0] == 4 && gt[1] == 1) || // .|1, 1|.
             (gt[0] == 0 && gt[1] == 3) || (gt[0] == 2 && gt[1] == 1)){  // .|0, 0|.
        result = HOM;
    }
    free(gt);
    return result;
}

float SnpParser::getVAF(const bcf_hdr_t *hdr, bcf1_t *line, const char *tag, hts_pos_t pos){
    
    int nvaf_arr = 0;
    float *vaf_ptr = nullptr;
    int checkTag = bcf_get_format_float(hdr, line, tag, &vaf_ptr, &nvaf_arr);
    fetchAndValidateTag(checkTag, tag, pos);
    float vaf = vaf_ptr[0];
    free(vaf_ptr);
    return vaf;
}

std::vector<std::string> SnpParser::splitString(const std::string &input) {
    std::vector<std::string> result;
    const char* str = input.data();
    const char* end = str + input.size();
    if (std::find(str, end, ',') == end) {
        result.push_back(std::string(str, end - str));
        return result;
    }

    while (str < end) {
        const char* comma = std::find(str, end, ',');
        size_t len = comma - str;
        result.push_back(std::string(str, len));
        if (comma == end) {
            break;
        }
        str = comma + 1;
    }
    return result;
}

void SnpParser::validateHeader(const std::vector<std::string>& fields) {
    if (fields.size() < columnCount) {
        std::cerr << "header columns mismatch: #CHROM\tPOS\tID\tREF\tALT" << std::endl;
        exit(EXIT_FAILURE);
    }
    std::string formatColumnsCheck;
    for (size_t i = 0; i < fields.size(); ++i) {
        if (fields[i] == "CHROM" && CHROM != i) formatColumnsCheck += fields[i] + " ";
        else if (fields[i] == "POS" && POS != i) formatColumnsCheck += fields[i] + " ";
        else if (fields[i] == "REF" && REF != i) formatColumnsCheck += fields[i] + " ";
        else if (fields[i] == "ALT" && ALT != i) formatColumnsCheck += fields[i] + " ";
    }
    if (!formatColumnsCheck.empty()){
        std::cerr << "vcf format columns mismatch: " << formatColumnsCheck << std::endl;
        exit(EXIT_FAILURE);
    }
}

std::array<std::string, 5> SnpParser::splitFieldsToArray(const char* ptr, size_t inputSize) {
    std::array<std::string, 5> fields;
    size_t index = 0;
    const char* start = ptr;
    const char* end = ptr + inputSize;
    while (start < end && index < columnCount) {
        const char* tab = std::find(start, end, '\t');
        if (tab == end) {
            fields[index++] = std::string(start, end - start);
            break;
        } else {
            fields[index++] = std::string(start, tab - start);
            start = tab + 1;
        }
    }
    return fields;
}

std::vector<std::string> SnpParser::splitFieldsToVector(const char* ptr, size_t inputSize) {
    std::vector<std::string> fields;
    size_t index = 0;
    const char* start = ptr;
    const char* end = ptr + inputSize;
    while (start < end && index < columnCount) {
        const char* tab = std::find(start, end, '\t');
        if (tab == end) {
            fields.push_back(std::string(start, end - start));
            break;
        } else {
            fields.push_back(std::string(start, tab - start));
            start = tab + 1;
        }
    }
    return fields;
}

int SnpParser::strToInt(const std::string &s) {
    int result = 0;
    for (const char c : s) {
        result = result * 10 + (c - '0');
    }
    return result;
}

bool SnpParser::findSNP(std::string chr, int position){
    std::map<std::string, std::map<int, RefAlt> >::iterator chrIter = chrVariant->find(chr);
    // empty chromosome
    if( chrIter == chrVariant->end() )
        return false;
    
    std::map<int, RefAlt>::iterator posIter = chrIter->second.find(position);
    // empty position
    if( posIter == chrIter->second.end() )
        return false;

    // If the variant is homozygous (homozygous is true), remove the SNP at this position from chrVariant 
    // and prioritize other variants.
    if (posIter->second.homozygous == true){
        (*chrVariant)[chr].erase(posIter);
        return false;
    }
        
    return true;
}

// SV
SVParser::SVParser(PhasingParameters &in_params, SnpParser &in_snpFile){
    params = &in_params;
    snpFile = &in_snpFile;
    
    chrVariant = new std::map<std::string, std::map<int, std::map<std::string ,bool> > >;
    
    if( params->svFile.find("gz") != std::string::npos ){
        // .vcf.gz 
        compressParser(params->svFile);
    }
    else if( params->svFile.find("vcf") != std::string::npos ){
        // .vcf
        unCompressParser(params->svFile);
    }

    // erase SV pos if this pos appear two or more times
    for(std::map<std::string, std::map<int, bool> >::iterator chrIter = posDuplicate.begin(); chrIter != posDuplicate.end() ; chrIter++){
        for(std::map<int, bool>::iterator posIter = (*chrIter).second.begin() ; posIter != (*chrIter).second.end() ; posIter++ ){
            if( (*posIter).second == true){
                std::map<int, std::map<std::string ,bool> >::iterator erasePosIter = (*chrVariant)[(*chrIter).first].find((*posIter).first);
                if(erasePosIter != (*chrVariant)[(*chrIter).first].end()){
                    (*chrVariant)[(*chrIter).first].erase(erasePosIter);
                }
            }
        }
    }
}

SVParser::~SVParser(){ 
    delete chrVariant;
}

void SVParser::parserProcess(std::string &input){
    if( input.substr(0, 2) == "##" ){

    }
    else if ( input.substr(0, 1) == "#" ){
        
    }
    else{
        std::istringstream iss(input);
        std::vector<std::string> fields((std::istream_iterator<std::string>(iss)),std::istream_iterator<std::string>());

        if( fields.size() == 0 )
            return;
        // trans to 0-base
        int pos = std::stoi( fields[1] ) - 1;
        std::string chr = fields[0];
                
        // find GT flag
        int colon_pos = 0;
        int gt_pos = fields[8].find("GT");
        for(int i =0 ; i< gt_pos ; i++){
            if(fields[8][i]==':')
                colon_pos++;
        }
        // find GT value start
        int current_colon = 0;
        int modify_start = 0;
        for(unsigned int i =0; i < fields[9].length() ; i++){
            if( current_colon >= colon_pos )
                break;
            if(fields[9][i]==':')
                current_colon++;  
            modify_start++;
        }
        bool filter = false;
                
        // homo GT
        if(fields[9][modify_start]==fields[9][modify_start+2]){
            filter = true;
        }
        // conflict pos with SNP
        if( (*snpFile).findSNP(chr,pos) ){
            filter = true;
        }
                
        std::map<int, bool>::iterator posIter = posDuplicate[chr].find(pos);
        // conflict pos with SV
        if( posIter == posDuplicate[chr].end() )
            posDuplicate[chr][pos] = false;
        else{
            posDuplicate[chr][pos] = true;
            filter = true;
        }
                
        if(filter){
            return;
        }
        
        // get read INFO
        int read_pos = fields[7].find("RNAMES=");
        // detected RNAMES included in INFO
        if( read_pos != -1 ){
            // Extract the position of "=" in "RNAMES="
            read_pos = fields[7].find("=",read_pos);
            read_pos++;
            // Capture the position of the ";" symbol at the end of the information in "RNAMES="
            int next_field = fields[7].find(";",read_pos);
            // Capture the range of read IDs included in the entire RNAMES
            std::string totalRead = fields[7].substr(read_pos,next_field-read_pos);
            std::stringstream totalReadStream(totalRead);
            // Extract each read ID individually
            std::string read;
            while(std::getline(totalReadStream, read, ','))
            {
               (*chrVariant)[chr][pos][read]= true;
            }
        }
    }
}

std::map<int, std::map<std::string ,bool> > SVParser::getVariants(std::string chrName){
    std::map<int, std::map<std::string ,bool> > targetVariants;
    std::map<std::string, std::map<int, std::map<std::string ,bool> > >::iterator chrIter = chrVariant->find(chrName);
    
    if( chrIter != chrVariant->end() )
        targetVariants = (*chrIter).second;
        
    return targetVariants;
}

void SVParser::writeResult(ChrPhasingResult &chrPhasingResult, double purity){
    this->purity = purity;
    
    if( params->svFile.find("gz") != std::string::npos ){
        // .vcf.gz 
        compressInput(params->svFile, params->resultPrefix+"_SV.vcf", chrPhasingResult);
    }
    else if( params->svFile.find("vcf") != std::string::npos ){
        // .vcf
        unCompressInput(params->svFile, params->resultPrefix+"_SV.vcf", chrPhasingResult);
    }
    return;
}

bool SVParser::findSV(std::string chr, int position){
    std::map<std::string, std::map<int, std::map<std::string ,bool> > >::iterator chrIter = chrVariant->find(chr);
    // empty chromosome
    if( chrIter == chrVariant->end() )
        return false;
    
    std::map<int, std::map<std::string ,bool>>::iterator posIter = chrIter->second.find(position);
    // empty position
    if( posIter == chrIter->second.end() )
        return false;
        
    return true;
}

BamParser::BamParser(std::string inputChrName, std::vector<std::string> inputBamFileVec, SnpParser &snpMap, SVParser &svFile, METHParser &modFile, const std::string &ref_string):chrName(inputChrName),BamFileVec(inputBamFileVec){
    
    // currentVariants = new std::map<int, RefAlt>;
    currentSV = new std::map<int, std::map<std::string ,bool> >;
    currentMod = new std::map<int, std::map<std::string ,RefAlt> >;
    
    // use chromosome to find recorded snp map
    //currentVariants = snpMap.getVariants(chrName);
    currentVariants = snpMap.getVariants_markindel(chrName, ref_string);
    // set skip variant start iterator
    firstVariantIter = currentVariants->begin();
    if( firstVariantIter == currentVariants->end() ){
        std::cerr<< "error chromosome name or empty map.\n";
        exit(1);
    }
    // set current chromosome SV map
    (*currentSV) = svFile.getVariants(chrName);
    firstSVIter = currentSV->begin();
    // set current chromosome MOD map
    (*currentMod) = modFile.getVariants(chrName);
    firstModIter = currentMod->begin();
    
}

BamParser::~BamParser(){
    // delete currentVariants;
    currentVariants = nullptr;
    delete currentSV;
    delete currentMod;
}

void BamParser::direct_detect_alleles(int lastSNPPos, int scanRightEdge, htsThreadPool &threadPool, PhasingParameters params, std::vector<ReadVariant> &readVariantVec, ClipCount &clipCount, const std::string &ref_string, amber::ContigSink *amberSink, cobalt::DepthSink *cobaltSink){
    
    // record SNP start iter
    std::map<int, RefAlt>::iterator tmpFirstVariantIter = firstVariantIter;
    // record SV start iter
    std::map<int, std::map<std::string ,bool> >::iterator tmpFirstSVIter = firstSVIter;
    // record MOD start iter
    std::map<int, std::map<std::string ,RefAlt> >::iterator tmpFirstModIter = firstModIter;
    
    for( auto bamFile: BamFileVec ){
        
        firstVariantIter = tmpFirstVariantIter;
        firstSVIter = tmpFirstSVIter;
        firstModIter = tmpFirstModIter;
        // 每個 BAM 各自從 contig 起點送入（見 amber::ContigSink::restartInput）
        if (amberSink != nullptr) {
            amberSink->restartInput();
        }

        // open bam file
        samFile *fp_in = hts_open(bamFile.c_str(),"r"); 
        // load reference file
        hts_set_fai_filename(fp_in, params.fastaFile.c_str() );
        // read header
        bam_hdr_t *bamHdr = sam_hdr_read(fp_in); 
        // initialize an alignment
        bam1_t *aln = bam_init1(); 
        hts_idx_t *idx = NULL;
        
        if ((idx = sam_index_load(fp_in, bamFile.c_str())) == 0) {
            std::cout<<"ERROR: Cannot open index for bam file\n";
            exit(1);
        }
        
        // 右界放寬到 scanRightEdge。amberSink 為 nullptr 時
        // scanRightEdge 由呼叫端設為 lastSNPPos，range 與整合前逐字相同。
        std::string range = chrName + ":1-" + std::to_string(scanRightEdge);
        hts_itr_t* iter = sam_itr_querys(idx, bamHdr, range.c_str());

        
        hts_set_opt(fp_in, HTS_OPT_THREAD_POOL, &threadPool);
        int result;
        while ((result = sam_itr_multi_next(fp_in, iter, aln)) >= 0) { 
            int flag = aln->core.flag;

            // ---- 共用掃描層的分派點 ----
            //
            // 共用層**零過濾**：三個消費者的納入條件不一致
            // （supplementary 與 MAPQ 兩格），任何上提到此處的過濾都會讓某一方少看到 read。
            // 因此 AMBER 消費者在 LongPhase-TO 自己的 filter **之前**取得原始記錄。
            if (amberSink != nullptr) {
                amberSink->consume(aln);
            }
            if (cobaltSink != nullptr) {
                cobaltSink->consume(aln);
            }

            // LongPhase-TO 消費者的閘門：
            // 原本的 iterator 是 chr:1-lastSNPPos，其記錄集合等價於「與 [1, lastSNPPos] 重疊」，
            // 對 mapped read 而言即 alignmentStart <= lastSNPPos。
            // BAM 依座標排序，放寬右界只在尾端追加記錄，故通過此閘門的子集合
            // 其內容與相對順序都與整合前逐筆相同 → readVariantVec 不變 → phasing 結果不變。
            if (aln->core.pos + 1 > lastSNPPos) {
                continue;
            }

            if (    aln->core.qual < params.mappingQuality  // mapping quality
                 || (flag & 0x4)   != 0  // read unmapped
                 || (flag & 0x100) != 0  // secondary alignment. repeat. 
                                         // A secondary alignment occurs when a given read could align reasonably well to more than one place.
                 || (flag & 0x400) != 0  // duplicate 
                 // (flag & 0x800) != 0  // supplementary alignment
                                         // A chimeric alignment is represented as a set of linear alignments that do not have large overlaps.
                 ){
                continue;
            }

            get_snp(*bamHdr,*aln,readVariantVec, clipCount, ref_string, params);
        }
        hts_idx_destroy(idx);
        bam_hdr_destroy(bamHdr);
        bam_destroy1(aln);
        hts_itr_destroy(iter);
        sam_close(fp_in);
    }
    
}


// 只有 ACP 消費者（AMBER／COBALT）的 contig。
//
// 與 direct_detect_alleles 的差別只有「沒有 LongPhase-TO 消費者」：不建 BamParser、
// 不碰候選變異、不碰參考序列。htslib 的開關檔樣板刻意與上面那份保持一致而非抽共用函式——
// 上面那份是 LongPhase-TO 既有行為的熱路徑，讓它維持原樣比省二十行重複碼重要。
void consumerOnlyContigScan(const std::string &bamFile, const std::string &chrName,
        int scanRightEdge, htsThreadPool &threadPool, const PhasingParameters &params,
        amber::ContigSink *amberSink, cobalt::DepthSink *cobaltSink){

    samFile *fp_in = hts_open(bamFile.c_str(),"r");
    hts_set_fai_filename(fp_in, params.fastaFile.c_str() );
    bam_hdr_t *bamHdr = sam_hdr_read(fp_in);
    bam1_t *aln = bam_init1();
    hts_idx_t *idx = NULL;

    if ((idx = sam_index_load(fp_in, bamFile.c_str())) == 0) {
        std::cout<<"ERROR: Cannot open index for bam file\n";
        exit(1);
    }

    std::string range = chrName + ":1-" + std::to_string(scanRightEdge);
    hts_itr_t* iter = sam_itr_querys(idx, bamHdr, range.c_str());

    // contig 不在 BAM header 內時 sam_itr_querys 回傳 nullptr。這本身不是錯誤：
    // AMBER 的 loci 檔可能含有此 BAM 沒有的 contig，該 contig 的位點就維持全零，
    // 與 amber_port 在同一情形下的行為相同（sam_itr_queryi 取不到 tid 即 continue）。
    //
    // **但它也是染色體命名不一致（"chr1" vs "1"）會表現出來的樣子**，而那種情形下
    // AMBER 會整條染色體靜默地全零。因此一律出聲，不讓它無聲通過。
    if (iter == NULL) {
        std::cerr << "warning: contig " << chrName
                  << " not found in BAM header; its loci stay at zero\n";
        hts_idx_destroy(idx);
        bam_hdr_destroy(bamHdr);
        bam_destroy1(aln);
        sam_close(fp_in);
        return;
    }

    hts_set_opt(fp_in, HTS_OPT_THREAD_POOL, &threadPool);
    int result;
    while ((result = sam_itr_multi_next(fp_in, iter, aln)) >= 0) {
        if (amberSink != nullptr) {
            amberSink->consume(aln);
        }
        if (cobaltSink != nullptr) {
            cobaltSink->consume(aln);
        }
    }

    hts_idx_destroy(idx);
    bam_hdr_destroy(bamHdr);
    bam_destroy1(aln);
    hts_itr_destroy(iter);
    sam_close(fp_in);
}


bool processCigarOperation(const uint32_t *cigar, int &cigarIndex, int cigarIndexEnd, int direction, int &remainingBases, int &readPos, int &refPos, int &cigarOp){
    cigarIndex += direction;

    while (cigarIndex < cigarIndexEnd && cigarIndex >= 0){
        cigarOp = bam_cigar_op(cigar[cigarIndex]);
        int cigarOpLen = bam_cigar_oplen(cigar[cigarIndex]);

        if (cigarOp == MATCH || cigarOp == SKIP || cigarOp == N || cigarOp == EQ || cigarOp == X){
            remainingBases += cigarOpLen;
            return true;
        }
        else if (cigarOp == INSERTION){
            readPos += cigarOpLen * direction;
        }
        else if (cigarOp == DELETION){
            refPos += cigarOpLen * direction;
        }
        else if (cigarOp == SOFT_CLIP || cigarOp == HARD_CLIP){
            return false;
        }
        else {
            return false;
        }
        cigarIndex += direction;
    }
    return false;
}

// Window size of the diff-ref walk (develop's default argument, the only value ever used).
// Offsets are stored as int8_t, so every offset (+-1 .. +-kDiffRefWindow) must fit in int8_t;
// the window is a compile-time constant so no caller can pass a size that would narrow.
static const int kDiffRefWindow = 100;
static_assert(kDiffRefWindow >= 1 && kDiffRefWindow <= 127, "diff-ref offsets are stored as int8_t");

// Writes the offsets of this direction to out (at most kDiffRefWindow entries) and returns how many.
int getOrderWindowsDiffRef(const uint32_t *cigar, int cigarIndex, const bam1_t &aln, const std::string &refString, int readPos, int remainingBases, int refPos, int direction, int8_t *out){
    const int windowSize = kDiffRefWindow;
    int count = 0;
    const int cigarIndexEnd = aln.core.n_cigar;
    const int readLen = aln.core.l_qseq;
    const int refLen = refString.length();
    int cigarOp = bam_cigar_op(cigar[cigarIndex]);
    const uint8_t *seq = bam_get_seq(&aln);

    
    for (int i = 1; i <= windowSize; i++){
        // While the current op advances and does not run out within the next steps,
        // walk them without the per-step CIGAR bookkeeping (same visits as the step below).
        if (remainingBases >= 2 && !(cigarOp == DELETION || cigarOp == SKIP || cigarOp == N)){
            const int lastStep = std::min(windowSize, i + remainingBases - 2);
            remainingBases -= lastStep - i + 1;
            for (; i <= lastStep; i++){
                readPos += direction;
                refPos += direction;
                if (readPos > readLen || refPos > refLen || readPos < 0 || refPos < 0) {
                    return count;
                }
                if (seq_nt16_str[bam_seqi(seq, readPos)] != refString[refPos]){
                    out[count++] = static_cast<int8_t>(i * direction);
                }
            }
            if (i > windowSize){
                return count;
            }
        }
        remainingBases-- ;
        // next cigar
        if (remainingBases == 0 || remainingBases == -1){
            if(!processCigarOperation(cigar, cigarIndex, cigarIndexEnd, direction, remainingBases, readPos, refPos, cigarOp)){
                return count;
            }
        }
        // '=' (EQ) consumes read and reference bases like M and X, so it is walked and compared here too.
        if (cigarOp == DELETION || cigarOp == SKIP || cigarOp == N){
            continue;
        }
        readPos += direction;
        refPos += direction;
        if (readPos > readLen || refPos > refLen || readPos < 0 || refPos < 0) {
            return count;
        }
        char read_base = seq_nt16_str[bam_seqi(seq, readPos)];
        char ref_base = refString[refPos];
        if (read_base != ref_base){
            out[count++] = static_cast<int8_t>(i * direction);
        }
    }
    return count;
}

void getWindowsDiffRef(const uint32_t *cigar, int cigarIndex, const bam1_t &aln, const std::string &refString, int readPos, int readOffset, int refPos, std::vector<int8_t> &offsets){
    const int cigarOpLen = bam_cigar_oplen(cigar[cigarIndex]);
    const int cigarOp = bam_cigar_op(cigar[cigarIndex]);
    int ForwardRemainingBases = 0;
    int ReversRemainingBases = 0;
    readPos += readOffset;
    if(cigarOp != INSERTION){
        ForwardRemainingBases = cigarOpLen - readOffset > 0 ? cigarOpLen - readOffset : 0;
        // Count the variant base itself, as ForwardRemainingBases does, so that the reverse walk
        // switches to the previous CIGAR operation only after the operation's first base.
        ReversRemainingBases = readOffset + 1;
    }

    // Collect both directions in a local buffer and append once (same values, same order) instead
    // of growing offsets by push_back. Reserve the capacity that push_back doubling would have
    // reached, so the allocation kept until addEdge has the same size as before, in one allocation.
    // each direction writes at most kDiffRefWindow offsets
    int8_t buf[2 * kDiffRefWindow];
    int count = getOrderWindowsDiffRef(cigar, cigarIndex, aln, refString, readPos, ReversRemainingBases, refPos, -1, buf);
    count += getOrderWindowsDiffRef(cigar, cigarIndex, aln, refString, readPos, ForwardRemainingBases, refPos, 1, buf + count);
    if (count > 0){
        size_t cap = offsets.capacity();
        while (cap < offsets.size() + static_cast<size_t>(count)){
            cap = cap ? 2 * cap : 1;
        }
        offsets.reserve(cap);
    }
    offsets.insert(offsets.end(), buf, buf + count);
}

static bool isCanonicalBaseCode(char base){
    switch(std::toupper(static_cast<unsigned char>(base))){
        case 'A':
        case 'C':
        case 'G':
        case 'T':
        case 'U':
        case 'N':
            return true;
        default:
            return false;
    }
}

static int countCanonicalBaseInRead(const bam1_t &aln, char canonicalBase){
    canonicalBase = std::toupper(static_cast<unsigned char>(canonicalBase));
    if(canonicalBase == 'U'){
        canonicalBase = 'T';
    }
    if(canonicalBase == 'N'){
        return aln.core.l_qseq;
    }

    int count = 0;
    const uint8_t *seq = bam_get_seq(&aln);
    for(int readPos = 0; readPos < aln.core.l_qseq; readPos++){
        char readBase = seq_nt16_str[bam_seqi(seq, readPos)];
        if(readBase == canonicalBase){
            count++;
        }
    }
    return count;
}

static char reverseComplementCanonicalBase(char canonicalBase){
    switch(std::toupper(static_cast<unsigned char>(canonicalBase))){
        case 'A':
            return 'T';
        case 'C':
            return 'G';
        case 'G':
            return 'C';
        case 'T':
        case 'U':
            return 'A';
        default:
            return canonicalBase;
    }
}

static bool parseMmDelta(const char *mmTag, size_t &idx, long &delta){
    if(!std::isdigit(static_cast<unsigned char>(mmTag[idx]))){
        return false;
    }

    delta = 0;
    while(std::isdigit(static_cast<unsigned char>(mmTag[idx]))){
        const int digit = mmTag[idx] - '0';
        if(delta > (std::numeric_limits<long>::max() - digit) / 10){
            return false;
        }
        delta = delta * 10 + digit;
        idx++;
    }
    return true;
}

static bool isMmTagWithinReadLength(const bam1_t &aln){
    uint8_t *mmAux = bam_aux_get(&aln, "MM");
    if(mmAux == nullptr){
        mmAux = bam_aux_get(&aln, "Mm");
    }
    if(mmAux == nullptr){
        return false;
    }

    const char *mmTag = bam_aux2Z(mmAux);
    if(mmTag == nullptr){
        return false;
    }

    size_t idx = 0;
    while(mmTag[idx] != '\0'){
        if(mmTag[idx] == ';'){
            idx++;
            continue;
        }

        const char canonicalBase = mmTag[idx++];
        if(!isCanonicalBaseCode(canonicalBase)){
            return false;
        }
        if(mmTag[idx] != '+' && mmTag[idx] != '-'){
            return false;
        }
        idx++;

        while(mmTag[idx] != '\0' && mmTag[idx] != ',' && mmTag[idx] != ';'){
            idx++;
        }

        if(mmTag[idx] == ';'){
            idx++;
            continue;
        }
        if(mmTag[idx] != ','){
            return false;
        }

        const char countedBase = (aln.core.flag & BAM_FREVERSE)
            ? reverseComplementCanonicalBase(canonicalBase)
            : canonicalBase;
        const int canonicalCount = countCanonicalBaseInRead(aln, countedBase);
        long consumedCanonicalBases = 0;
        while(mmTag[idx] == ','){
            idx++;
            long delta = 0;
            if(!parseMmDelta(mmTag, idx, delta)){
                return false;
            }
            const long remainingCanonicalBases =
                static_cast<long>(canonicalCount) - consumedCanonicalBases;
            if(remainingCanonicalBases <= 0 || delta >= remainingCanonicalBases){
                return false;
            }
            consumedCanonicalBases += delta + 1;
        }

        if(mmTag[idx] == ';'){
            idx++;
        }
        else if(mmTag[idx] != '\0'){
            return false;
        }
    }
    return true;
}

static std::vector<int> buildReadToRefMap(const bam1_t &aln){
    std::vector<int> readToRef(aln.core.l_qseq, -1);
    uint32_t *cigar = bam_get_cigar(&aln);
    int readPos = 0;
    int refPos = aln.core.pos;

    for(uint32_t i = 0; i < aln.core.n_cigar; i++){
        int cigarOp = bam_cigar_op(cigar[i]);
        int cigarOpLen = bam_cigar_oplen(cigar[i]);

        if(cigarOp == MATCH || cigarOp == EQ || cigarOp == X){
            for(int j = 0; j < cigarOpLen; j++){
                if(readPos >= 0 && readPos < aln.core.l_qseq){
                    readToRef[readPos] = refPos;
                }
                readPos++;
                refPos++;
            }
        }
        else if(cigarOp == INSERTION || cigarOp == SOFT_CLIP){
            readPos += cigarOpLen;
        }
        else if(cigarOp == DELETION || cigarOp == SKIP){
            refPos += cigarOpLen;
        }
        else if(cigarOp == HARD_CLIP || cigarOp == N){
            continue;
        }
    }

    return readToRef;
}

static std::string getReadSequence(const bam1_t &aln){
    std::string sequence;
    sequence.reserve(aln.core.l_qseq);
    const uint8_t *encoded = bam_get_seq(&aln);
    for(int queryPos = 0; queryPos < aln.core.l_qseq; queryPos++){
        sequence.push_back(seq_nt16_str[bam_seqi(encoded, queryPos)]);
    }
    return sequence;
}

static std::vector<methyl_xgb_feature_extraction::CigarOp> getMethylXgbCigar(const bam1_t &aln){
    std::vector<methyl_xgb_feature_extraction::CigarOp> result;
    result.reserve(aln.core.n_cigar);
    const uint32_t *cigar = bam_get_cigar(&aln);
    for(uint32_t i = 0; i < aln.core.n_cigar; i++){
        result.emplace_back(bam_cigar_opchr(cigar[i]), bam_cigar_oplen(cigar[i]));
    }
    return result;
}

void BamParser::collectMethylXgbVariantObservations(const bam1_t &aln, ReadVariant &readResult){
    if(currentVariants == nullptr || currentVariants->empty()){
        return;
    }

    const int alignmentStart = aln.core.pos;
    const int alignmentEnd = bam_endpos(&aln);
    std::map<int, RefAlt>::const_iterator variantIter = currentVariants->lower_bound(alignmentStart);
    const std::string querySequence = getReadSequence(aln);
    const std::vector<methyl_xgb_feature_extraction::CigarOp> cigar = getMethylXgbCigar(aln);

    while(variantIter != currentVariants->end() && variantIter->first < alignmentEnd){
        const size_t refLength = variantIter->second.Ref.length();
        const size_t altLength = variantIter->second.Alt.length();
        const VariantType variantType = refLength == 1 && altLength == 1
            ? SNP
            : (refLength != altLength ? INDEL : VARIANT_UNDEFINED);
        if(variantType == VARIANT_UNDEFINED){
            variantIter++;
            continue;
        }
        const methyl_xgb_feature_extraction::AlleleObservation observation =
            methyl_xgb_feature_extraction::classifyAlleleAtAnchor(
                alignmentStart,
                variantIter->first,
                variantIter->second.Ref,
                variantIter->second.Alt,
                querySequence,
                bam_is_rev(&aln),
                cigar
            );
        if(observation.rawDetailEligible){
            readResult.methylXgbVariantVec.emplace_back(
                variantIter->first,
                observation.exactAllele,
                true,
                variantType
            );
        }
        variantIter++;
    }
}

void BamParser::collectMethylCalls(const bam1_t &aln, ReadVariant &readResult, float methHighThreshold, float methLowThreshold){
    if(!isMmTagWithinReadLength(aln)){
        return;
    }

    hts_base_mod_state *modState = hts_base_mod_state_alloc();
    if(modState == nullptr){
        return;
    }

    if(bam_parse_basemod(&aln, modState) < 0){
        hts_base_mod_state_free(modState);
        return;
    }

    std::vector<int> readToRef = buildReadToRefMap(aln);
    hts_base_mod mods[10];
    int readPos = 0;
    int n = 0;

    while((n = bam_next_basemod(&aln, modState, mods, 10, &readPos)) > 0){
        if(readPos < 0 || readPos >= aln.core.l_qseq){
            continue;
        }
        int refPos = readToRef[readPos];
        if(refPos < 0){
            continue;
        }

        for(int i = 0; i < n && i < 10; i++){
            if(mods[i].qual >= 0 &&
               (mods[i].modified_base == 'm' || mods[i].modified_base == 'h') &&
               (mods[i].canonical_base == 'C' || mods[i].canonical_base == 'c')){
                float probability = static_cast<float>(mods[i].qual) / 255.0f;
                if(probability >= methHighThreshold){
                    readResult.methylVec.emplace_back(refPos, METHYL_HIGH, probability);
                }
                else if(probability <= methLowThreshold){
                    readResult.methylVec.emplace_back(refPos, METHYL_LOW, probability);
                }
            }
        }
    }

    hts_base_mod_state_free(modState);
}

void BamParser::get_snp(const bam_hdr_t &bamHdr, const bam1_t &aln, std::vector<ReadVariant> &readVariantVec, ClipCount &clipCount, const std::string &ref_string, const PhasingParameters &params){

    ReadVariant *tmpReadResult = new ReadVariant();
    (*tmpReadResult).read_name = bam_get_qname(&aln);
    (*tmpReadResult).source_id = bamHdr.target_name[aln.core.tid];
    (*tmpReadResult).mapping_quality = aln.core.qual;
    (*tmpReadResult).reference_start = aln.core.pos;
    (*tmpReadResult).is_reverse = bam_is_rev(&aln);
    const int flag = aln.core.flag;
    (*tmpReadResult).methylXgbEligible =
        aln.core.qual >= 10 &&
        (flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP)) == 0;
    if((*tmpReadResult).methylXgbEligible &&
       somatic_refinement::shouldCollectMethylCalls(params.purity, params.enableMethylXgb)){
        collectMethylCalls(aln, *tmpReadResult, params.methylXgbMethHigh, params.methylXgbMethLow);
        collectMethylXgbVariantObservations(aln, *tmpReadResult);
    }
    
    // position relative to reference
    int ref_pos = aln.core.pos;

    // position relative to read
    int query_pos = 0;
    
    // Skip variants that are to the left of this read
    while( firstVariantIter != currentVariants->end() && (*firstVariantIter).first < ref_pos )
        firstVariantIter++;
    
    // Skip structure variants that are to the left of this read
    while( firstSVIter != currentSV->end() && (*firstSVIter).first < ref_pos )
        firstSVIter++;
    
    // Skip modify that are to the left of this read
    while( firstModIter != currentMod->end() && (*firstModIter).first < ref_pos )
        firstModIter++;

    // set variant start for current alignment
    std::map<int, RefAlt>::iterator currentVariantIter = firstVariantIter;
    
    // set structure variant start for current alignment
    std::map<int, std::map<std::string ,bool> >::iterator currentSVIter = firstSVIter;
     
    // set modify start for current alignment
    std::map<int, std::map<std::string ,RefAlt> >::iterator currentModIter = firstModIter;

    // set cigar pointer and number of cigar
    uint32_t *cigar = bam_get_cigar(&aln);
    int aln_core_n_cigar = aln.core.n_cigar;
    uint8_t* nm_tag = bam_aux_get(&aln, "NM"); // get the nm_tag in the bam
    int nm_value = bam_aux2i(nm_tag); // get the nm_value in the read

    int cigar_del_oplen = 0; // count the total deletion length
    int cigar_indel_oplen = 0; // count the total insertion length
    int cigar_clip_oplen = 0; // count the total clip length (hard+soft)
    int cigar_total_oplen = 0; // count the total cigar length
    
    // reading cigar to detect varaint on this read
    for(int i = 0; i < aln_core_n_cigar ; i++ ){
        
        // get current cigar type and cigar length
        int cigar_op = bam_cigar_op(cigar[i]);
        int cigar_oplen = bam_cigar_oplen(cigar[i]);
        
        // get the starting position of each variant currently.
        int modPos = currentModIter != currentMod->end()
            ? currentModIter->first
            : std::numeric_limits<int>::max();
        int svPos = currentSVIter != currentSV->end()
            ? currentSVIter->first
            : std::numeric_limits<int>::max();
        int variantPos = currentVariantIter != currentVariants->end()
            ? currentVariantIter->first
            : std::numeric_limits<int>::max();
        
        // get the first variant detected by the alignment.
        while( currentVariantIter != currentVariants->end() && variantPos < ref_pos ){
            currentVariantIter++;
            variantPos = currentVariantIter != currentVariants->end()
                ? currentVariantIter->first
                : std::numeric_limits<int>::max();
        }
        
        // Processing the region covered by the current CIGAR operator
        // Determine if any variant is included in the current CIGAR operator
        while( ( currentModIter     != currentMod->end()      && modPos     < ref_pos + cigar_oplen ) || 
               ( currentSVIter      != currentSV->end()       && svPos      < ref_pos + cigar_oplen ) || 
               ( currentVariantIter != currentVariants->end() && variantPos < ref_pos + cigar_oplen )){
            
            // modification's position is minimal
            if( ( currentVariantIter == currentVariants->end() || modPos < variantPos ) &&
                ( currentSVIter      == currentSV->end()       || modPos < svPos ) &&
                  currentModIter     != currentMod->end() ){
                
                // check this read contain modification
                std::map<std::string ,RefAlt>::iterator readIter = (*currentModIter).second.find(bam_get_qname(&aln));
                if( readIter != (*currentModIter).second.end() && modPos < variantPos ){
                    
                    // check varaint strand in vcf file is same as bam file
                    if( (*readIter).second.is_reverse == bam_is_rev(&aln) ){
                        int allele = ((*readIter).second.is_modify ? 0 : 1) ;
                        // using this quality to identify modification forward/reverse
                        int quality = (bam_is_rev(&aln) ? MOD_REVERSE_STRAND : MOD_FORWARD_STRAND);
                        Variant *tmpVariant = new Variant(modPos, allele, quality );
                        // push mod into result vector
                        (*tmpReadResult).variantVec.push_back( (*tmpVariant) );
                        delete tmpVariant;
                    }
                }
                currentModIter++;
                modPos = currentModIter != currentMod->end()
                    ? currentModIter->first
                    : std::numeric_limits<int>::max();
            }
            // SV's position is minimal
            else if( ( currentVariantIter == currentVariants->end() || svPos < variantPos ) &&
                     ( currentModIter     == currentMod->end()      || svPos < modPos ) &&
                       currentSVIter      != currentSV->end()){
                        
                std::map<std::string ,bool>::iterator readIter = (*currentSV)[svPos].find(bam_get_qname(&aln));
                // If this read not contain SV, it means this read is the same as reference genome.
                // default this read the same as ref
                int allele = REF_ALLELE; 
                // this read contain SV.
                if( readIter != (*currentSV)[svPos].end() ){
                    allele = ALT_ALLELE;
                }
                // use quality SV_HET to identify SVs
                // push this SV to vector
                Variant *tmpVariant = new Variant(svPos, allele, SV );
                (*tmpReadResult).variantVec.push_back( (*tmpVariant) );
                delete tmpVariant;
                // next SV iter
                currentSVIter++;
                svPos = currentSVIter != currentSV->end()
                    ? currentSVIter->first
                    : std::numeric_limits<int>::max();
            }

            // SNP's position is minimal
            else if( ( currentSVIter      == currentSV->end()  || variantPos < svPos ) &&
                     ( currentModIter     == currentMod->end() || variantPos < modPos ) &&
                       currentVariantIter != currentVariants->end() ){
                
                // CIGAR operators: MIDNSHP=X correspond 012345678
                // 0: alignment match (can be a sequence match or mismatch)
                // 7: sequence match
                // 8: sequence mismatch                
                if( cigar_op == 0 || cigar_op == 7 || cigar_op == 8 ){
                    int refAlleleLen = (*currentVariantIter).second.Ref.length();
                    int altAlleleLen = (*currentVariantIter).second.Alt.length();
                    int offset = variantPos - ref_pos;
                    int base_q = VARIANT_UNDEFINED;
                    int allele = Allele_UNDEFINED;
                    
                    // The position of the variant exceeds the length of the read.
                    if( query_pos + offset + 1 > int(aln.core.l_qseq) ){
                        delete tmpReadResult;
                        return;
                    }

                    // SNP
                    if( refAlleleLen == 1 && altAlleleLen == 1){
                        char base = seq_nt16_str[bam_seqi(bam_get_seq(&aln), query_pos + offset)];
                        if(base == (*currentVariantIter).second.Ref[0])
                            allele = REF_ALLELE;
                        else if(base == (*currentVariantIter).second.Alt[0])
                            allele = ALT_ALLELE;

                        base_q = bam_get_qual(&aln)[query_pos + offset];
                    } 
            
                    // insertion
                    //if( refAlleleLen == 1 && altAlleleLen != 1 && align.op[i+1] == 1 && i+1 < align.cigar_len){
                    if( refAlleleLen == 1 && altAlleleLen != 1 && i+1 < aln_core_n_cigar){
                
                        // currently, qseq conversion is not performed. Below is the old method for obtaining insertion sequence.
                
                        // uint8_t *qstring = bam_get_seq(aln); 
                        // qseq[i] = seq_nt16_str[bam_seqi(qstring,i)]; 
                        // std::string prevIns = ( align.op[i-1] == 1 ? qseq.substr(prev_query_pos, align.ol[i-1]) : "" );

                        if ( ref_pos + cigar_oplen - 1 == variantPos && bam_cigar_op(cigar[i+1]) == 1 ) {
                            allele = ALT_ALLELE;
                        }
                        else {
                            allele = REF_ALLELE;
                        }
                        // using this quality to identify indel
                        base_q = INDEL;
                        if ( (*currentVariantIter).second.is_danger ) {
                            base_q = DANGER_INDEL ;
                        }
                    } 
            
                    // deletion
                    //if( refAlleleLen != 1 && altAlleleLen == 1 && align.op[i+1] == 2 && i+1 < align.cigar_len){
                    if( refAlleleLen != 1 && altAlleleLen == 1 && i+1 < aln_core_n_cigar) {

                        if ( ref_pos + cigar_oplen - 1 == variantPos && bam_cigar_op(cigar[i+1]) == 2 ) {
                            allele = ALT_ALLELE;
                        }
                        else {
                            allele = REF_ALLELE;
                        }
                        // using this quality to identify indel
                        base_q = INDEL;
                        if ( (*currentVariantIter).second.is_danger ) {
                            base_q = DANGER_INDEL ;
                        }
                    } 
            
                    if( allele != -1 ){
                        // record snp result
                        (*tmpReadResult).variantVec.emplace_back(variantPos, allele, base_q, currentVariantIter->second.homozygous);
                        getWindowsDiffRef(cigar, i, aln, ref_string, query_pos, offset, variantPos, (*tmpReadResult).variantVec.back().diffRefOffsets);
                    }
                    currentVariantIter++;
                    variantPos = currentVariantIter != currentVariants->end()
                        ? currentVariantIter->first
                        : std::numeric_limits<int>::max();
                }
                else break;
            }
        }
        // Exclude the case where, in a homopolymer deletion, a hom variant position 
        // that is less than the het variant position prevents the het variant from being pushed.
        while( currentVariantIter != currentVariants->end() && 
               (*currentVariantIter).second.homozygous == true && 
               (*currentVariantIter).first < ref_pos + cigar_oplen) {
            currentVariantIter++;
        }
        
        // Preparing to process the next CIGAR operator.
        
        // CIGAR operators: MIDNSHP=X correspond 012345678
        // 0: alignment match (can be a sequence match or mismatch)
        // 7: sequence match
        // 8: sequence mismatch
        if( cigar_op == 0 || cigar_op == 7 || cigar_op == 8 ){
            query_pos += cigar_oplen;
            ref_pos += cigar_oplen;
	        cigar_total_oplen += cigar_oplen;
        }
        // 1: insertion to the reference
        else if( cigar_op == 1 ){
            query_pos += cigar_oplen;
	        cigar_indel_oplen += cigar_oplen;
            cigar_total_oplen += cigar_oplen;
        }
        else if( cigar_op == 2 ){
            
            // If a reference is given
            // it will determine whether the SNP falls in the homopolymer
            // and start the processing of the SNP fall in the alignment GAP
            if(ref_string != "" && currentVariantIter != currentVariants->end()){
                int del_len = cigar_oplen;
                if ( ref_pos + del_len + 1 == (*currentVariantIter).first ){
                    //if( homopolymerLength((*currentVariantIter).first , ref_string) >=3 ){
                        // special case
                    //}
                }
                else if( (*currentVariantIter).first >= ref_pos  && (*currentVariantIter).first < ref_pos + del_len ){
                    // check snp in homopolymer
                    if( homopolymerLength((*currentVariantIter).first , ref_string) >=3 ){
                        
                        int refAlleleLen = (*currentVariantIter).second.Ref.length();
                        int altAlleleLen = (*currentVariantIter).second.Alt.length();
                        int base_q = VARIANT_UNDEFINED;
                        
                        if( query_pos + 1 > aln.core.l_qseq ){
                            delete tmpReadResult;
                            return;
                        }

                        int allele = -1;
                        // SNP
                        if( refAlleleLen == 1 && altAlleleLen == 1){
                            // get the next match
                            char base = seq_nt16_str[bam_seqi(bam_get_seq(&aln), query_pos)];
                            if( base == (*currentVariantIter).second.Ref[0] ){
                                allele = REF_ALLELE;
                            }
                            else if( base == (*currentVariantIter).second.Alt[0] ){
                                allele = ALT_ALLELE;
                            }
                            base_q = bam_get_qual(&aln)[query_pos];
                        }
                        // the read deletion contain VCF's deletion
                        else if( refAlleleLen != 1 && altAlleleLen == 1 ){

                            if( refAlleleLen != 1 && altAlleleLen == 1){
                                //std::string delSeq = ref_string.substr(ref_pos - 1, align.ol[i] + 1);
                                //std::string refSeq = (*currentVariantIter).second.Ref;
                                //std::string altSeq = (*currentVariantIter).second.Alt;

                                allele = ALT_ALLELE;
                                // using this quality to identify indel
                                base_q = INDEL;
                            }
                            else if ( allele == -1 ) {
                                allele = REF_ALLELE;
                                // using this quality to identify indel
                                base_q = INDEL;
                            }
                            
                        }
                        
                        if(allele != -1){
                            Variant *tmpVariant = new Variant((*currentVariantIter).first, allele, base_q);
                            (*tmpReadResult).variantVec.push_back( (*tmpVariant) );
                            currentVariantIter++;
                            delete tmpVariant;
                        }

                    }
                }
            }
            ref_pos += cigar_oplen;
	        cigar_del_oplen += cigar_oplen;
            cigar_indel_oplen += cigar_oplen;
            cigar_total_oplen += cigar_oplen;
        }
        // 3: skipped region from the reference
        else if( cigar_op == 3 ){
            ref_pos += cigar_oplen;
            cigar_total_oplen += cigar_oplen;
        }
        // 4: soft clipping (clipped sequences present in SEQ)
        else if( cigar_op == 4 ){
            query_pos += cigar_oplen;
            cigar_clip_oplen += cigar_oplen;
            cigar_total_oplen += cigar_oplen;
            getClip(ref_pos, i, cigar_oplen, clipCount);
        }
        // 5: hard clipping (clipped sequences NOT present in SEQ)
        else if( cigar_op == 5 ){
            cigar_clip_oplen += cigar_oplen;
            cigar_total_oplen += cigar_oplen;
            getClip(ref_pos, i, cigar_oplen, clipCount);
        }
        // 6: padding (silent deletion from padded reference)
        else if(cigar_op == 6 ){
            cigar_total_oplen += cigar_oplen;
        }
        else{
            std::cerr<< "alignment find unsupported CIGAR operation from read: " << bam_get_qname(&aln) << "\n";
            exit(1);
        }
    }
    int num_of_mismatch = nm_value - cigar_indel_oplen; // count the num of mismatch without indel
    int length = cigar_total_oplen - cigar_clip_oplen - cigar_del_oplen; // count the legth of read without clipping
    double mmrate = ((float)num_of_mismatch / (float)length)*100;

    // if the mmrate is too high mark the read as fakeRead
    if( mmrate > params.mismatchRate ){
      (*tmpReadResult).fakeRead = true;
    }
    else{
      (*tmpReadResult).fakeRead = false;
    }
    //float error_rate = nm_value / length;
    
    const bool retainForMethylXgb =
        (*tmpReadResult).methylXgbEligible &&
        !(*tmpReadResult).methylXgbVariantVec.empty() &&
        !(*tmpReadResult).methylVec.empty();
    if(!(*tmpReadResult).variantVec.empty() || retainForMethylXgb){
      (*tmpReadResult).sort();
      readVariantVec.push_back(std::move(*tmpReadResult));
    }
    
    //std::cout<< "readname: " << bam_get_qname(&aln) << "\tnm_value: " << nm_value << "\tcigar_total_oplen: " << cigar_total_oplen << "\tcigar_clip_oplen: " << cigar_clip_oplen << "\tcigar_indel_oplen: " << cigar_indel_oplen << "\tmm_rate: " << mm_rate << "\n";
    //std::cout << bamHdr.target_name[aln.core.tid] << "\treadname: " << bam_get_qname(&aln) << "\t" << mmrate << "\n";
    delete tmpReadResult;
}

void BamParser::getClip(int pos, int clipFrontBack, int len, ClipCount &clipCount){
    if (len > 5){
        // Initialize clipCount[pos] if it doesn't exist
        if (clipCount.find(pos) == clipCount.end()) {
            clipCount[pos] = {0, 0};
        }
        if (clipFrontBack == FRONT){
            clipCount[pos][FRONT]++;
        }
        else {
            clipCount[pos][BACK]++;
        }
    }
}

METHParser::METHParser(PhasingParameters &in_params, SnpParser &in_snpFile, SVParser &in_svFile){
	params = &in_params;
    snpFile = &in_snpFile;
    svFile = &in_svFile;
    representativePos=-1;
    upMethPos = -1;
    
    chrVariant = new std::map<std::string, std::map<int, std::map<std::string ,RefAlt> > >;
    representativeMap = new std::map<int, int >;
    
    if( params->modFile.find("gz") != std::string::npos ){
        // .vcf.gz 
        compressParser(params->modFile);
    }
    else if( params->modFile.find("vcf") != std::string::npos ){
        // .vcf
        unCompressParser(params->modFile);
    }
}

void METHParser::writeResult(ChrPhasingResult &chrPhasingResult, double purity){
    this->purity = purity;
    
    if( params->modFile.find("gz") != std::string::npos ){
        // .vcf.gz 
        compressInput(params->modFile, params->resultPrefix+"_mod.vcf", chrPhasingResult);
    }
    else if( params->modFile.find("vcf") != std::string::npos ){
        // .vcf
        unCompressInput(params->modFile, params->resultPrefix+"_mod.vcf", chrPhasingResult);
    }
    return;
}

METHParser::~METHParser(){
	delete chrVariant;
    delete representativeMap;
}

void METHParser::parserProcess(std::string &input){
    // header
    if( input.substr(0, 1) != "#" ){
        std::istringstream iss(input);
        std::vector<std::string> fields((std::istream_iterator<std::string>(iss)),std::istream_iterator<std::string>());

        if( fields.size() == 0 ){
            return;
        }
        
        // trans 1-base position to 0-base
        int pos = std::stoi( fields[1] ) - 1;
        std::string chr = fields[0];
                
        // find GT flag
        int colon_pos = 0;
        int gt_pos = fields[8].find("GT");
        for(int i =0 ; i< gt_pos ; i++){
            if(fields[8][i]==':')
                colon_pos++;
        }
        
        // In a series of consecutive methylation positions, 
        // the first methylation position will be used as the representative after merging.
        if( upMethPos + 1 != pos ){
            representativePos = pos;
        }
        
        // find GT value start
        int current_colon = 0;
        int modify_start = 0;
        for(unsigned int i =0; i < fields[9].length() ; i++){
            if( current_colon >= colon_pos )
                break;
            if(fields[9][i]==':')
                current_colon++;  
            modify_start++;
        }
       
        // homo GT
        if(fields[9][modify_start]==fields[9][modify_start+2]){
            return;
        }
        
        // conflict pos with SNP and SV
        if( (*snpFile).findSNP(chr,pos) || (*svFile).findSV(chr,pos) ){
            return;
        }
        
        bool is_reverse;
        // get strand
        if(fields[7].find("RS=P") != std::string::npos){
            is_reverse = false;
        }
        else if(fields[7].find("RS=N") != std::string::npos){
            is_reverse = true;
        }
        else{
            return;
        }
        
        // parse MR and NR reads
        // get modification reads (MR) INFO
        int read_pos = fields[7].find("MR=");
        read_pos = fields[7].find("=",read_pos);
        read_pos++;
                
        int next_field = fields[7].find(";",read_pos);
        std::string totalRead = fields[7].substr(read_pos,next_field-read_pos);
        std::stringstream totalMonReadStream(totalRead);
        
        // Extract the reads in the MR string. These reads contain methylation.
        std::string read;
        while(std::getline(totalMonReadStream, read, ',')){
            RefAlt tmp;
            tmp.is_reverse = is_reverse;
            tmp.is_modify = true;
            (*chrVariant)[chr][representativePos][read]= tmp;
        }
        
        // get nonmodification reads (NR) INFO
        read_pos = fields[7].find("NR=");
        read_pos = fields[7].find("=",read_pos);
        read_pos++;
        
        next_field = fields[7].find(";",read_pos);
        totalRead = fields[7].substr(read_pos,next_field-read_pos);
        std::stringstream totalnonModReadStream(totalRead);
        
        // Extract the reads in the NR string. These reads not contain methylation.
        while(std::getline(totalnonModReadStream, read, ',')){
            RefAlt tmp;
            tmp.is_reverse = is_reverse;
            tmp.is_modify = false;
            (*chrVariant)[chr][representativePos][read]= tmp;
        }
        
        // Record the positions corresponding to the current representative position
        (*representativeMap)[pos]= representativePos;  
        upMethPos = pos;
    }
}

std::map<int, std::map<std::string ,RefAlt> > METHParser::getVariants(std::string chrName){
    std::map<int, std::map<std::string ,RefAlt> > targetVariants;
    std::map<std::string, std::map<int, std::map<std::string ,RefAlt> > >::iterator chrIter = chrVariant->find(chrName);
    
    if( chrIter != chrVariant->end() )
        targetVariants =  (*chrIter).second;
        
    return targetVariants;
}

GenomicWriter::GenomicWriter(const std::string& resultPrefix, 
                           const std::vector<std::string>& chrName,
                           const std::map<std::string, ChrInfo>& chrInfoMap)
    : resultPrefix(resultPrefix)
    , chrName(chrName)
    , chrInfoMap(chrInfoMap)
    , buffer()
{
    buffer.reserve(BUFFER_SIZE);
}

GenomicWriter::~GenomicWriter() {
}

void GenomicWriter::openFile(std::ofstream& file, const std::string& filename) {
    file.open(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open file: " + filename);
    }
}

void GenomicWriter::flushBuffer(std::ofstream& file) {
    if (!buffer.empty()) {
        file << buffer;
        buffer.clear();
        buffer.reserve(BUFFER_SIZE);
    }
}

std::string GenomicWriter::generateRandomColor() {
    return std::to_string(colorDist(rng)) + "," + 
           std::to_string(colorDist(rng)) + "," + 
           std::to_string(colorDist(rng));
}

void GenomicWriter::appendToBED(std::ofstream& file, const std::string& chr, 
                               int start, int end, const std::string& name,
                               double score, const std::string& strand) {
    std::string color = generateRandomColor();
    
    buffer.append(chr)
          .append("\t")
          .append(std::to_string(start))
          .append("\t")
          .append(std::to_string(end))
          .append("\t")
          .append(name)
          .append("\t")
          .append(std::to_string(score))
          .append("\t")
          .append(strand)
          .append("\t")
          .append(std::to_string(start))
          .append("\t")
          .append(std::to_string(end))
          .append("\t")
          .append(color)
          .append("\n");
          
    if (buffer.size() >= BUFFER_SIZE) {
        flushBuffer(file);
    }
}

void GenomicWriter::measureTime(const std::string& message, bool output, std::function<void()> func) {
    if (!output) return;

    std::time_t start = time(NULL);
    std::cerr << "Writing " << message << " results... ";
    func();
    std::cerr << difftime(time(NULL), start) << "s\n";
}

void GenomicWriter::writeLOHSegments(std::ofstream &ofs) {
    for(const auto& chr : chrName) {
        for(const auto& segment : chrInfoMap.at(chr).LOHSegments) {
            appendToBED(ofs, chr, segment.start, segment.end, "LOH", segment.ratio, ".");
        }
    }
}

void GenomicWriter::writeSmallGenomicEvent(std::ofstream &ofs) {
    for(const auto& chr : chrName) {
        for(const auto& segment : chrInfoMap.at(chr).smallGenomicEventRegion) {
            appendToBED(ofs, chr, segment.first, segment.second, "SGE", 0, ".");
        }
    }
}

void GenomicWriter::writeLargeGenomicEvent(std::ofstream &ofs) {
    for(const auto& chr : chrName) {
        const auto& intervals = chrInfoMap.at(chr).largeGenomicEventInterval;
        if(intervals.empty()) continue;
        
        auto it = intervals.begin();
        auto end = intervals.end();
        // Handle first interval
        // appendToBED(ofs, chr, *it - 1, *it, "LGE", 0, ".");
        // Handle remaining intervals
        auto prev = it++;
        for(; it != end; ++it, ++prev) {
            appendToBED(ofs, chr, *prev, *it, "LGE", 0, ".");
        }
    }
}

void GenomicWriter::write(std::ofstream &ofs, std::function<void()> func) {
    try {
        func();
        flushBuffer(ofs);
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
    }
}

void GenomicWriter::writeLOH() {
    std::ofstream ofs;
    openFile(ofs, resultPrefix + "_LOH.bed");
    write(ofs, [this, &ofs]() { writeLOHSegments(ofs); });
}
void GenomicWriter::writeSGE() {
    std::ofstream ofs;
    openFile(ofs, resultPrefix + "_SGE.bed");
    write(ofs, [this, &ofs]() { writeSmallGenomicEvent(ofs); });
}

void GenomicWriter::writeLGE() {
    std::ofstream ofs;
    openFile(ofs, resultPrefix + "_LGE.bed");
    write(ofs, [this, &ofs]() { writeLargeGenomicEvent(ofs); });
    ofs.close();
}

void GenomicWriter::writeAllEvents() {
    std::ofstream ofs;
    openFile(ofs, resultPrefix + "_GE.bed");
    write(ofs, [this, &ofs]() { writeLargeGenomicEvent(ofs); });
    write(ofs, [this, &ofs]() { writeSmallGenomicEvent(ofs); });
    write(ofs, [this, &ofs]() { writeLOHSegments(ofs); });
    ofs.close();
}
