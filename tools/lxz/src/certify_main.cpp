#include "certify.hpp"
using namespace lxz;
int main(int argc, char **argv) {
    try {
        if (argc != 7) {
            std::cerr << "lxzcertify MODEL ITERATE EXACT_CANDIDATE RESULT lower|upper TOLERANCE\n";
            return 1;
        }
        std::string bound = argv[5];
        if (bound != "lower" && bound != "upper")
            throw std::runtime_error("invalid bound");
        auto start = std::chrono::steady_clock::now();
        auto result = certify_iterate(load_model(argv[1]), argv[2], argv[3], bound, argv[6]);
        result.pop_back();
        result +=
            ",\"seconds\":" +
            std::to_string(
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) +
            "}";
        std::ofstream out(argv[4]);
        out << result << '\n';
        if (!out)
            throw std::runtime_error("cannot write exact certificate result");
        std::cout << result << '\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "error: " << e.what() << '\n';
        return 2;
    }
}
