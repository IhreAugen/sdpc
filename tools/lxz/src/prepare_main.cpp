#include "common_kernel.hpp"
#include "exposure.hpp"
#include "certify.hpp"
using namespace lxz;

int main(int argc, char **argv) {
    try {
        if (argc < 2)
            throw std::runtime_error("expected import, coordinate, or kernel command");
        auto start = std::chrono::steady_clock::now();
        Model result;
        std::string command = argv[1];
        if (command == "search" && argc == 5) {
            bool found = search_exposure(load_model(argv[2]), argv[3], argv[4]);
            std::cout << "{\"status\":\"" << (found ? "exact_exposure_found" : "no_exact_exposure")
                      << "\"}\n";
            return found ? 0 : 3;
        }
        if (command == "positive" && argc == 4) {
            auto model = load_model(argv[2]);
            auto xs = iterate_array(read_text(argv[3]), "x");
            if (model.rows != model.eq_offset || xs.size() != size_t(model.n))
                throw std::runtime_error("positive-center check requires equality-eliminated coordinates");
            std::vector<Q> x;
            for (const auto &value : xs)
                x.push_back(rational(value));
            auto rows = model_rows(model);
            for (const auto block : model.blocks) {
                std::vector<Q> matrix(block.size * block.size);
                for (int i = 0; i < block.size * block.size; ++i) {
                    const auto &row = rows[block.offset + i];
                    matrix[i] = row.constant;
                    for (const auto &[j, value] : row.terms)
                        matrix[i] += value * x[j];
                }
                exact_positive_definite(matrix, block.size);
            }
            std::cout << "{\"status\":\"exact_positive_definite\"}\n";
            return 0;
        }
        if (command == "import" && argc == 6) {
            result = import_directory(argv[2], {{"λ", rational(argv[3])},
                                                 {"h", rational(argv[4])}});
            save_model(result, argv[5]);
        } else if (command == "coordinate" && argc == 5) {
            auto reduction = exact_reduce(load_model(argv[2]), argv[4]);
            result = std::move(reduction.model);
            save_model(result, argv[3]);
        } else if (command == "kernel" && argc == 5) {
            result = common_kernel_reduce(load_model(argv[2]), argv[4]);
            save_model(result, argv[3]);
        } else if (command == "expose" && argc == 5) {
            result = expose_face(load_model(argv[2]), argv[3]);
            save_model(result, argv[4]);
        } else {
            throw std::runtime_error("invalid arguments for " + command);
        }
        auto info = model_info(result);
        info.pop_back();
        std::cout << info << ",\"seconds\":"
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                  << "}\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "error: " << e.what() << '\n';
        return 2;
    }
}
