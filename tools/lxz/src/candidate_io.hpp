#pragma once
#include "model.hpp"
namespace lxz {
inline std::vector<std::string> iterate_array(const std::string &text, const std::string &key) {
    auto at = text.find("\"" + key + "\"");
    if (at == std::string::npos)
        return {};
    at = text.find('[', at);
    if (at == std::string::npos)
        throw std::runtime_error("bad iterate array");
    ++at;
    std::vector<std::string> out;
    while (true) {
        while (at < text.size() && std::isspace(static_cast<unsigned char>(text[at])))
            ++at;
        if (at == text.size())
            throw std::runtime_error("truncated iterate array");
        if (text[at] == ']')
            break;
        if (text[at] != '\"')
            throw std::runtime_error("iterate numbers must be strings");
        auto end = text.find('"', ++at);
        if (end == std::string::npos)
            throw std::runtime_error("truncated iterate value");
        out.push_back(text.substr(at, end - at));
        at = end + 1;
        while (at < text.size() && std::isspace(static_cast<unsigned char>(text[at])))
            ++at;
        if (at < text.size() && text[at] == ',') {
            ++at;
            continue;
        }
        if (at < text.size() && text[at] == ']')
            break;
        throw std::runtime_error("invalid iterate separator");
    }
    return out;
}

}
