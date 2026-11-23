#ifndef SCAN_TO_CAD_CORE_STATUS_HPP
#define SCAN_TO_CAD_CORE_STATUS_HPP

// Lightweight status value (SPEC §6.1): a code and a message.
// No exceptions and no file I/O (SPEC §3.2, §6.1).

#include <string>
#include <utility>

namespace scan_to_cad {

enum class StatusCode {
    Ok,
    Error
};

class [[nodiscard]] Status {
public:
    // Default-constructed status is Ok.
    Status() = default;

    [[nodiscard]] static Status ok() { return Status(); }

    [[nodiscard]] static Status error(std::string message) {
        return Status(StatusCode::Error, std::move(message));
    }

    [[nodiscard]] bool is_ok() const { return code_ == StatusCode::Ok; }
    [[nodiscard]] StatusCode code() const { return code_; }
    [[nodiscard]] const std::string& message() const { return message_; }

private:
    Status(StatusCode code, std::string message)
        : code_(code), message_(std::move(message)) {}

    StatusCode code_ = StatusCode::Ok;
    std::string message_;
};

}  // namespace scan_to_cad

#endif  // SCAN_TO_CAD_CORE_STATUS_HPP
