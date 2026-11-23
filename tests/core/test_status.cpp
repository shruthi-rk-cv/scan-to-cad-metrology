// Unit tests for scan_to_cad::Status (SPEC §6.1).

#include <string>
#include <utility>

#include <gtest/gtest.h>

#include "core/status.hpp"

using scan_to_cad::Status;
using scan_to_cad::StatusCode;

TEST(Status, DefaultConstructedIsOk) {
    const Status s;
    EXPECT_TRUE(s.is_ok());
    EXPECT_EQ(s.code(), StatusCode::Ok);
    EXPECT_TRUE(s.message().empty());
}

TEST(Status, OkFactoryIsOk) {
    const Status s = Status::ok();
    EXPECT_TRUE(s.is_ok());
    EXPECT_EQ(s.code(), StatusCode::Ok);
    EXPECT_TRUE(s.message().empty());
}

TEST(Status, ErrorFactoryCarriesCodeAndMessage) {
    const Status s = Status::error("registration failed");
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(s.code(), StatusCode::Error);
    EXPECT_EQ(s.message(), "registration failed");
}

TEST(Status, ErrorWithEmptyMessageIsStillError) {
    const Status s = Status::error("");
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(s.code(), StatusCode::Error);
    EXPECT_TRUE(s.message().empty());
}

TEST(Status, CopyPreservesCodeAndMessage) {
    const Status original = Status::error("copy me");
    const Status copy = original;  // NOLINT: copy is the behaviour under test
    EXPECT_EQ(copy.code(), StatusCode::Error);
    EXPECT_EQ(copy.message(), "copy me");
    EXPECT_EQ(original.message(), "copy me");
}

TEST(Status, MovePreservesCodeAndMessage) {
    Status original = Status::error("move me");
    const Status moved = std::move(original);
    EXPECT_EQ(moved.code(), StatusCode::Error);
    EXPECT_EQ(moved.message(), "move me");
}

TEST(Status, AssignmentReplacesState) {
    Status s = Status::error("first");
    s = Status::ok();
    EXPECT_TRUE(s.is_ok());
    EXPECT_TRUE(s.message().empty());
    s = Status::error("second");
    EXPECT_FALSE(s.is_ok());
    EXPECT_EQ(s.message(), "second");
}
