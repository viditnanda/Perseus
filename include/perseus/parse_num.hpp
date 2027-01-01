// Numbers from text, all of it or an error: std::stoi, stoll and stod stop at the first character they cannot use, so that
// "0:2" would read as 0 and "2.5" as the integer 2.
#pragma once
#include <limits>
#include <stdexcept>
#include <string>

namespace perseus {
[[noreturn]] inline void bad_number(const std::string& t, const char* kind, const std::string& where) {
    throw std::runtime_error((where.empty() ? "" : where + ": ") + "expected " + kind + ", got '" + t + "'");
}
inline long long to_int64(const std::string& t, const std::string& where = "") {
    size_t used = 0; long long v = 0;
    try { v = std::stoll(t, &used); } catch (const std::out_of_range&) { bad_number(t, "an integer that fits in 64 bits", where); } catch (const std::invalid_argument&) { used = 0; }
    if (!used || used != t.size()) bad_number(t, "an integer", where);
    return v;
}
inline unsigned long long to_uint64(const std::string& t, const std::string& where = "") {
    if (t.empty() || t.find_first_not_of("0123456789") != std::string::npos) bad_number(t, "a nonnegative integer", where);
    try { return std::stoull(t); } catch (const std::out_of_range&) { bad_number(t, "an integer that fits in 64 bits", where); }
}
inline int to_int(const std::string& t, const std::string& where = "") {
    const long long v = to_int64(t, where);
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max()) bad_number(t, "an integer that fits in 32 bits", where);
    return (int)v;
}
inline double to_double(const std::string& t, const std::string& where = "") {
    size_t used = 0; double v = 0;
    try { v = std::stod(t, &used); } catch (const std::out_of_range&) { bad_number(t, "a number within the range of double", where); } catch (const std::invalid_argument&) { used = 0; }
    if (!used || used != t.size()) bad_number(t, "a number", where);
    return v;
}
} // namespace perseus
