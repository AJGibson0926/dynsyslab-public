#pragma once
// Dotted paths into a JSON result (analytic stage outputs, ${id.result.PATH}, result tables).
// Segments are object keys; on an array a segment is an index (a negative one counts from the end)
// or "length", the number of entries. Returns nullptr where the path does not exist.
#include <dynsyslab/workflow/Json.hpp>

#include <cstdlib>
#include <string>
#include <variant>

namespace dynsyslab::workflow::experiment_detail {

inline const json::Value* findResultPath(const json::Value& root, const std::string& path, json::Value& scratch) {
    const json::Value* node = &root;
    std::size_t begin = 0;
    while (!path.empty() && begin <= path.size()) {
        const auto dot = path.find('.', begin);
        const auto segment = path.substr(begin, dot == std::string::npos ? std::string::npos : dot - begin);
        if (segment.empty()) return nullptr;
        if (const auto* array = std::get_if<json::Value::Array>(&node->storage())) {
            if (segment == "length") {
                scratch = json::Value(double(array->size()));
                node = &scratch;
            } else {
                char* end = nullptr;
                const long index = std::strtol(segment.c_str(), &end, 10);
                if (*end != '\0') return nullptr;
                const long size = static_cast<long>(array->size());
                const long at = index < 0 ? size + index : index;
                if (at < 0 || at >= size) return nullptr;
                node = &(*array)[static_cast<std::size_t>(at)];
            }
        } else if (const auto* object = std::get_if<json::Value::Object>(&node->storage())) {
            const auto found = object->find(segment);
            if (found == object->end()) return nullptr;
            node = &found->second;
        } else {
            return nullptr;
        }
        if (dot == std::string::npos) break;
        begin = dot + 1;
    }
    return node;
}

}  // namespace dynsyslab::workflow::experiment_detail
