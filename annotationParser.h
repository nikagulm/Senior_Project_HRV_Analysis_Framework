//annotationParser.h
//declares AnnotationParser, which reads the .atr annotation file of a PhysioNet record
//returns the positions of the heartbeats marked by cardiologists
#ifndef ANNOTATIONPARSER_H
#define ANNOTATIONPARSER_H
#include <string>
#include <vector>

class AnnotationParser {
public:
    std::vector<int> parse(const std::string& fileName);
};

#endif