#pragma once

#include <string>
#include <vector>

#include "StaveController.h"

class StaveFakeHitRateScanner {
    public:
        StaveFakeHitRateScanner(
            std::shared_ptr<StaveController> stavePtr,
            double noisy_thr = 1e-5)
            : stave(std::move(stavePtr)),
            thr(noisy_thr) {};

        void fhr_scan(
            std::string path,
            int n_it);

        std::shared_ptr<StaveController> stave;

    private:
        double thr;

        std::map<int, std::vector<std::pair<int,int>>> hit_map;

        void prepare_scan();
};