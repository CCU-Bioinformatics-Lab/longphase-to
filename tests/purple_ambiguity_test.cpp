// Check the per-region BAF ambiguity threshold of fitPurityGrid (purple/PurpleFitting.h): a region uses 0.5
// only when its flag is set (its BAF was replaced by the phased segment BAF), otherwise PURPLE's
// depth-dependent expected BAF, exactly as without flags.
#include "purple/PurpleFitting.h"

#include <cstdio>
#include <vector>

using namespace purple;

static ObservedRegion region(const char *chromosome, int start, double baf, double ratio, int bafCount)
{
    ObservedRegion r;
    r.segment.chromosome = chromosome;
    r.segment.start = start;
    r.segment.end = start + 999999;
    r.bafCount = bafCount;
    r.observedBaf = baf;
    r.observedTumorRatio = ratio;
    r.germlineStatus = GermlineStatus::DIPLOID;
    return r;
}

static bool same(const std::vector<FittedPurity> &a, const std::vector<FittedPurity> &b)
{
    if(a.size() != b.size()){ return false; }
    for(size_t i = 0; i < a.size(); ++i){
        if(a[i].purity != b[i].purity || a[i].ploidy != b[i].ploidy || a[i].score != b[i].score){ return false; }
    }
    return true;
}

int main()
{
    // region 0: folded BAF 0.55, below the expected BAF at depth 50 (about 0.56) but above 0.5
    // region 1: BAF 0.8, above both thresholds; region 2: balanced-looking 0.52
    std::vector<ObservedRegion> regions = {
        region("1", 1, 0.55, 1.0, 400), region("2", 1, 0.80, 0.8, 300), region("3", 1, 0.52, 1.0, 500)};
    std::vector<const ObservedRegion *> pointers;
    for(const auto &r : regions){ pointers.push_back(&r); }
    const int depth = 50;
    int failures = 0;

    const auto none = fitPurityGrid(pointers, depth, 1);
    const std::vector<char> zeros(regions.size(), 0), ones(regions.size(), 1), onlyHigh = {0, 1, 0};
    if(!same(none, fitPurityGrid(pointers, depth, 1, &zeros))){
        std::printf("FAIL: all flags 0 differs from no flags\n"); ++failures;
    }
    // region 1 is above both thresholds, so flagging only it must not change any score
    if(!same(none, fitPurityGrid(pointers, depth, 1, &onlyHigh))){
        std::printf("FAIL: flagging a region above both thresholds changed the fit\n"); ++failures;
    }
    // flagging regions 0 and 2 switches them to the 0.5 threshold and must change the scores
    if(same(none, fitPurityGrid(pointers, depth, 1, &ones))){
        std::printf("FAIL: flagging regions below the expected BAF did not change the fit\n"); ++failures;
    }
    if(failures != 0){ return 1; }
    std::printf("PASS: PURPLE per-region BAF ambiguity threshold\n");
    return 0;
}
