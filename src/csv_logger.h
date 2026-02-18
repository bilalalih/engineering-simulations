#pragma once
#include <fstream>
#include <string>
#include <vector>

class CsvLogger {
public:
  explicit CsvLogger(const std::string& path);
  ~CsvLogger();

  void write_header(const std::vector<std::string>& cols);
  void write_row(const std::vector<double>& vals);

  bool good() const;

private:
  std::ofstream out_;
  bool header_written_ = false;
};
