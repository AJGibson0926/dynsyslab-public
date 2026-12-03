#include <dynsyslab/core/ArchivedDriver.hpp>

namespace dynsyslab::core {

SinusoidalDriver archivedDriver(const json::Value& metadata) {
    for (const auto* driver : {&metadata.at("system_driver"), &metadata.at("system_configuration").at("driver"),
                               &metadata.at("driver")})
        if (!driver->isNull())  // solves write phase_rad; queries and older records phase_radians
            return {driver->at("amplitude").number(), driver->at("frequency_hz").number(),
                    driver->at("phase_rad").number(driver->at("phase_radians").number())};
    return {};
}

json::Value driverJson(const SinusoidalDriver& driver) {
    return json::Value::Object{{"amplitude", driver.amplitude}, {"frequency_hz", driver.frequencyHz},
                               {"phase_rad", driver.phaseRadians}};
}

}  // namespace dynsyslab::core
