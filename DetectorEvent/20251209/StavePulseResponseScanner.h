#pragma once

#include <string>
#include <vector>
#include <memory>
#include <map>
#include "StaveController.h"

class StavePulseResponseScanner {
public:
    StavePulseResponseScanner(
        std::shared_ptr<StaveController> stavePtr)
        : stave(std::move(stavePtr)) {}

    void pulse_response_scan(const std::string& output_path);

    std::shared_ptr<StaveController> stave;

private:
    // Bad pixels: chip_id -> (col,row) vector
    std::map<int, std::vector<std::pair<int,int>>> bad_pixels;
};
