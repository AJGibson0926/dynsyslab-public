#include <dynsyslab/core/SweepProblem.hpp>

#include <dynsyslab/core/Json.hpp>

#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <utility>
#include <variant>

namespace dynsyslab::core {
namespace {

// Numbers rounded to 12 significant digits, as the point store's keys round them (SweepKeys.cpp).
json::Value rounded(const json::Value& value) {
    if (const auto* number = std::get_if<double>(&value.storage())) {
        char text[40];
        std::snprintf(text, sizeof(text), "%.12g", *number);
        const double result = std::strtod(text, nullptr);
        return json::Value(result == 0.0 ? 0.0 : result);
    }
    if (const auto* array = std::get_if<json::Value::Array>(&value.storage())) {
        json::Value::Array result;
        for (const auto& item : *array) result.push_back(rounded(item));
        return json::Value(std::move(result));
    }
    if (const auto* object = std::get_if<json::Value::Object>(&value.storage())) {
        json::Value::Object result;
        for (const auto& [key, item] : *object) result[key] = rounded(item);
        return json::Value(std::move(result));
    }
    return value;
}

}  // namespace

std::string sweepProblem(const std::string& descriptionJson) {
    const auto description = json::parse(descriptionJson);
    json::Value holder(json::Value::Object{{"system", description.at("system")}});
    for (const auto& axis : description.at("axes").array()) {
        const auto path = axis.array().empty() ? std::string() : axis.array().front().string();
        if (path.empty()) continue;
        try { json::setPath(holder, path, json::Value{}); } catch (const std::exception&) {}
    }
    json::Value::Object section;
    for (const auto& [name, value] : description.at("section").object())
        if (name != "cycles_per_block" && name != "transient" && name != "segments") section[name] = value;
    return json::dump(rounded(json::Value(json::Value::Object{{"system", holder.at("system")},
        {"axes", description.at("axes")}, {"section", json::Value(std::move(section))}})));
}

}  // namespace dynsyslab::core
