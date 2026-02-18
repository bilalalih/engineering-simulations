#include "csv_logger.h"
#include <iomanip>
#include <stdexcept>

CsvLogger::CsvLogger(const std::string& path): out_(path, std::ios::trunc) {
  if (!out_) throw std::runtime_error("Failed to open CSV file: " + path);

  out_ << std::setprecision(17);
}

CsvLogger::~CsvLogger() {
  if(out_)  out_.flush();
}

void CsvLogger::write_header(const std::vector<std::string>& cols) {
  if (!out_) return;

  for(size_t i = 0; i < cols.size(); ++i) {
    out_ << cols[i];

    if(i + 1 < cols.size()) out_ << ",";

  }
  out_ << "\n";
  header_written_ = true;
}

void CsvLogger::write_row(const std::vector<double>& vals) {
  if(!out_) return;
  if(!header_written_) throw std::runtime_error("CSV header not written");

  for(size_t i = 0; i < vals.size(); ++i) {
    out_ << vals[i];
    if(i + 1 < vals.size()) out_ << ",";
  }
  out_ << "\n";
}

bool CsvLogger::good() const {
  return static_cast<bool>(out_);
}
