#ifndef PURPLE_FITTING_H
#define PURPLE_FITTING_H

#include <vector>
#include "PurpleTypes.h"

namespace purple {

// excludeAllosomes：tumor-only 不以 X、Y 擬合（PURPLE 4.0～4.3 的 isAllosome 條件、官方 README 的
// tumor-only 說明）。預設 false＝現行 4.4 行為（只排除 Y）。
std::vector<const ObservedRegion *> selectFittingRegions(const std::vector<ObservedRegion> &regions, bool excludeAllosomes = false);
// halfAmbiguous 非 nullptr 時與 regions 同序；為 1 的段以 0.5 取代 expectedBaf(averageTumorDepth)。
// phased 段 BAF 只在 haplotype 層級折疊一次，平衡段的期望值就是 0.5（PurplePhasedBaf.h）；
// 沒有改成 phased 值的段仍是逐位點折疊的中位數，照 PURPLE 用 expectedBaf。
std::vector<FittedPurity> fitPurityGrid(const std::vector<const ObservedRegion *> &regions, int averageTumorDepth, int threads,
        const std::vector<char> *halfAmbiguous = nullptr);
BestFit selectTumorOnlyBestFit(const std::vector<FittedPurity> &fits, const std::vector<ObservedRegion> &regions);
// halfAmbiguous 非 nullptr 時與 regions 同序；為 1 的段以 0.5 取代 expectedBaf（phased 段 BAF 的擬合段）。
std::vector<ObservedRegion> fitObservedRegions(
        const std::vector<ObservedRegion> &regions, const FittedPurity &fit, int averageTumorDepth, Gender gender,
        const std::vector<char> *halfAmbiguous = nullptr);
void dumpFittingRegions(const std::vector<const ObservedRegion *> &regions);
void dumpPurityGrid(const std::vector<FittedPurity> &fits);
void dumpBestFit(const BestFit &best);
void dumpFittedRegions(const std::vector<ObservedRegion> &regions);

}

#endif
