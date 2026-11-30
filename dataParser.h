//dataParser.h
//declares DataParser, which reads the .dat signal file of a PhysioNet record
//in format 212 or 16 and stores the samples of both channels
#ifndef DATAPARSER_H
#define DATAPARSER_H
#include <string>
#include <vector>

class DataParser {
public:
    std::vector<int> parseFormat212(const std::string& fileName);
    std::vector<int> parseFormat16(const std::string& fileName);
    std::vector<int> getChannel1() const;
    std::vector<int> getChannel2() const;

private:
    std::vector<int> channel1;
    std::vector<int> channel2;

};

#endif