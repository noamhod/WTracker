// #ifndef EVENTMONITOR_H
// #define EVENTMONITOR_H

// #include <string>
// #include <vector>

// class EventMonitor {
// public:
//     EventMonitor(const std::string& runNumber, const std::string& libPath);
//     void runAnalysis();

// private:
//     std::string runNumber_;
//     std::string libPath_;
//     std::string inputDir_;
//     std::string outputBase_;

//     void loadLibrary();
//     void processEvents();
//     void prepareOutputDirs(int staveId, int chipId);
//     void plotAndSaveResults(const std::vector<std::vector<int>>& hitMap, int staveId, int chipId);
//     void calculateAndShowClusterSizes(const std::vector<std::vector<int>>& hitMap, int staveId, int chipId);
//     void calculateOccupancy(const std::vector<std::vector<int>>& hitMap, int staveId, int chipId);
// };

// #endif // EVENTMONITOR_H


#ifndef EVENTMONITOR_H
#define EVENTMONITOR_H

#include <string>
#include <vector>
#include <map>

class EventMonitor {
public:
    EventMonitor(const std::string& runNumber, const std::string& libPath);
    void runAnalysis();

private:
    std::string runNumber_;
    std::string libPath_;
    std::string inputDir_;
    std::string outputBase_;

    std::map<std::pair<int, int>, std::vector<std::vector<int>>> hitMaps;
    std::map<std::pair<int, int>, std::vector<int>> clusterSizes;
    std::map<std::pair<int, int>, std::vector<int>> pixelOccs;
    std::map<std::pair<int, int>, std::vector<int>> frameStats;

    std::map<int, std::vector<int>> globalClusterSizes;
    std::map<int, std::vector<int>> globalFrameStats;
    std::map<int, std::vector<int>> chipsInEvent;
    std::map<int, std::vector<double>> avgDetectorOcc;
    std::map<int, std::vector<double>> eventProcTime;

    void loadLibrary();
    void processEvents();
    void prepareOutputDirs(int staveId, int chipId);

    void savePixelOccupancy(const std::vector<std::vector<int>>& hitMap, int staveId, int chipId);
    void saveClusterSize(const std::vector<int>& clusterSizes, int staveId, int chipId);
    void saveFrameStats(const std::vector<int>& frameStats, int staveId, int chipId);
    void saveGlobalClusterSize(const std::vector<int>& clusterSizes, int staveId);
    void saveGlobalFrameStats(const std::vector<int>& frameStats, int staveId);
    void saveChipsInEvent(const std::vector<int>& chipsInEvent, int staveId);
    void saveAverageDetectorOcc(const std::vector<double>& occupancies, int staveId);
    void saveEventProcTime(const std::vector<double>& times, int staveId);
};

#endif // EVENTMONITOR_H
