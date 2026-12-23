#include <dynsyslab/workflow/JobTemplates.hpp>

#include <dynsyslab/core/Settings.hpp>

#include <stdexcept>

namespace dynsyslab::workflow {
std::vector<std::string> jobTemplateNames() { return {"solve", "postprocess", "estimate"}; }

json::Value jobTemplate(const std::string& name) {
    if (name == "solve" || name == "postprocess" || name == "estimate") return core::settings::value("job-templates", name);
    throw std::invalid_argument("template must be solve, postprocess or estimate");
}

}  // namespace dynsyslab::workflow
