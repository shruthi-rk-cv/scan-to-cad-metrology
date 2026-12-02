// SHA-256 (core/sha256.hpp) and file identity (io/file_hash.hpp), SPEC §18.1,
// §18.5. Known-answer vectors: FIPS 180-4 / NIST examples (empty, "abc", the
// 448-bit message, one million 'a') and padding/block-boundary lengths
// (55, 56, 63, 64, 65, 119, 120, 128 bytes of 'a'); the boundary and file
// digests were produced independently with Python hashlib. Tests are exact
// (no numerical tolerance).

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>

#include "core/sha256.hpp"
#include "io/file_hash.hpp"

namespace {

using scan_to_cad::Sha256;

TEST(Sha256Test, FipsKnownAnswers) {
    EXPECT_EQ(Sha256::hex_of(""),
              "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    EXPECT_EQ(Sha256::hex_of("abc"),
              "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    EXPECT_EQ(Sha256::hex_of("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
              "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
}

TEST(Sha256Test, PaddingAndBlockBoundaries) {
    const struct {
        std::size_t n;
        const char* hex;
    } cases[] = {
        {55, "9f4390f8d30c2dd92ec9f095b65e2b9ae9b0a925a5258e241c9f1e910f734318"},
        {56, "b35439a4ac6f0948b6d6f9e3c6af0f5f590ce20f1bde7090ef7970686ec6738a"},
        {63, "7d3e74a05d7db15bce4ad9ec0658ea98e3f06eeecf16b4c6fff2da457ddc2f34"},
        {64, "ffe054fe7ae0cb6dc65c3af9b61d5209f439851db43d0ba5997337df154668eb"},
        {65, "635361c48bb9eab14198e76ea8ab7f1a41685d6ad62aa9146d301d4f17eb0ae0"},
        {119, "31eba51c313a5c08226adf18d4a359cfdfd8d2e816b13f4af952f7ea6584dcfb"},
        {120, "2f3d335432c70b580af0e8e1b3674a7c020d683aa5f73aaaedfdc55af904c21c"},
        {128, "6836cf13bac400e9105071cd6af47084dfacad4e5e302c94bfed24e013afb73e"},
    };
    for (const auto& c : cases) {
        EXPECT_EQ(Sha256::hex_of(std::string(c.n, 'a')), c.hex) << c.n;
    }
}

TEST(Sha256Test, MillionAsAndIncrementalUpdatesAgree) {
    const std::string million(1000000, 'a');
    const std::string expected = "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0";
    EXPECT_EQ(Sha256::hex_of(million), expected);
    // Incremental updates with irregular chunk sizes, including 0, 1, 63, 64, 65.
    Sha256 h;
    const std::size_t sizes[] = {0, 1, 63, 64, 65, 7, 1000, 4096, 3};
    std::size_t pos = 0, k = 0;
    while (pos < million.size()) {
        const std::size_t n = std::min(sizes[k++ % 9], million.size() - pos);
        h.update(million.data() + pos, n);
        pos += n;
    }
    EXPECT_EQ(h.finish_hex(), expected);
    // The object is reusable after finish_hex().
    h.update("abc", 3);
    EXPECT_EQ(h.finish_hex(), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
}

TEST(FileHashTest, HashesTheBytesOfARegularFile) {
    namespace fs = std::filesystem;
    const fs::path d = fs::temp_directory_path() / "file_hash_test";
    fs::remove_all(d);
    fs::create_directories(d);
    std::string bytes;
    for (int i = 0; i < 200000; ++i) bytes.push_back(static_cast<char>(i % 251));
    {
        std::ofstream f(d / "data.bin", std::ios::binary);
        f.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    }
    scan_to_cad::FileIdentity id;
    ASSERT_TRUE(scan_to_cad::hash_file((d / "data.bin").string(), id).is_ok());
    EXPECT_EQ(id.file_name, "data.bin");
    EXPECT_EQ(id.size_bytes, 200000u);
    // Independent value (Python hashlib) for bytes i % 251, i < 200000.
    EXPECT_EQ(id.sha256, "e24bc62381f1224fbbb74688663f8f9743b9680b193edd666835e97b06e730eb");
    EXPECT_EQ(id.sha256, Sha256::hex_of(bytes));
    fs::remove_all(d);
}

TEST(FileHashTest, ErrorsNamePathAndLeaveTheOutputUnchanged) {
    scan_to_cad::FileIdentity id;
    id.file_name = "keep";
    const auto missing = scan_to_cad::hash_file("/nonexistent/path/x.bin", id);
    EXPECT_FALSE(missing.is_ok());
    EXPECT_NE(missing.message().find("/nonexistent/path/x.bin"), std::string::npos);
    EXPECT_EQ(id.file_name, "keep");
    EXPECT_FALSE(scan_to_cad::hash_file(std::filesystem::temp_directory_path().string(), id).is_ok());
}

}  // namespace
