#pragma once
#include "model.hpp"
#include <optional>

namespace lxz {
// Part R1：精确稀疏消元。每个主元行的主元取最大变量编号并归一化为 1。
// 行中其余变量编号严格小于主元，因此可按变量编号递增建立重构映射。
struct Elimination {
    Affine remainder;
    std::vector<std::pair<int, Q>> factors;
};
inline void json_affine(std::ostream &out, const Affine &a) {
    out << "{\"constant\":\"" << a.constant << "\",\"terms\":[";
    bool first = true;
    for (const auto &[j, v] : a.terms) {
        if (!first)
            out << ',';
        first = false;
        out << '[' << j << ",\"" << v << "\"]";
    }
    out << "]}";
}
inline void json_factors(std::ostream &out, const std::vector<std::pair<int, Q>> &factors) {
    out << '[';
    bool first = true;
    for (const auto &[j, v] : factors) {
        if (!first)
            out << ',';
        first = false;
        out << '[' << j << ",\"" << v << "\"]";
    }
    out << ']';
}
class ExactBasis {
  public:
    std::vector<std::optional<Affine>> rows;
    int rank = 0;
    explicit ExactBasis(int n) : rows(n) {}
    Elimination reduce(Affine a) const {
        Elimination result;
        auto it = a.terms.end();
        while (it != a.terms.begin()) {
            --it;
            int j = it->first;
            if (rows[j]) {
                Q factor = it->second;
                result.factors.emplace_back(j, factor);
                a.add(*rows[j], -factor);
                // 本次更新只会引入编号小于 j 的变量；较大自由变量不必重访。
                it = a.terms.lower_bound(j);
            }
        }
        result.remainder = std::move(a);
        return result;
    }
    bool insert(const Affine &source, int source_row, std::ostream &certificate, bool &first_step) {
        auto result = reduce(source);
        int pivot = result.remainder.terms.empty() ? -1 : result.remainder.terms.rbegin()->first;
        if (pivot < 0 && result.remainder.constant != 0)
            throw std::runtime_error("exact inconsistent equality, source row " +
                                     std::to_string(source_row));
        Q divisor = pivot < 0 ? Q(1) : result.remainder.terms.at(pivot);
        result.remainder.scale(Q(1) / divisor);
        if (!first_step)
            certificate << ',';
        first_step = false;
        certificate << "{\"kind\":\"equation\",\"source_row\":" << source_row << ",\"factors\":";
        json_factors(certificate, result.factors);
        certificate << ",\"new_pivot\":" << pivot << ",\"divisor\":\"" << divisor
                    << "\",\"basis\":";
        json_affine(certificate, result.remainder);
        certificate << '}';
        if (pivot < 0)
            return false;
        if (rows[pivot])
            throw std::runtime_error("internal duplicate pivot");
        rows[pivot] = std::move(result.remainder);
        ++rank;
        return true;
    }
};
inline std::vector<Affine> model_rows(const Model &model) {
    std::vector<Affine> result(model.rows);
    for (int i = 0; i < model.rows; ++i)
        result[i].constant = model.b[i];
    for (const auto &entry : model.entries)
        result[entry.row].terms[entry.col] += entry.value;
    for (auto &row : result)
        row.clean();
    return result;
}
inline Affine substitute(const Affine &a, const std::vector<Affine> &map) {
    Affine out;
    out.constant = a.constant;
    for (const auto &[j, v] : a.terms)
        out.add(map.at(j), v);
    return out;
}
struct Reduction {
    Model model;
    int original_rank = 0, final_rank = 0, removed_coordinates = 0, rounds = 0;
    std::vector<int> free_indices;
    std::vector<Affine> reconstruction;
    std::vector<std::vector<int>> retained;
};
inline Reduction exact_reduce(const Model &original, const std::string &certificate_path) {
    Reduction output;
    auto rows = model_rows(original);
    ExactBasis basis(original.n);
    std::ofstream proof(certificate_path);
    if (!proof)
        throw std::runtime_error("cannot write reduction certificate");
    proof << "{\"format\":\"LXZ_COORDINATE_FACE_1\",\"original_variables\":" << original.n
          << ",\"steps\":[";
    bool first_step = true;
    for (int i = original.eq_offset; i < original.rows; ++i) {
        basis.insert(rows[i], i, proof, first_step);
        if ((i - original.eq_offset) % 1000 == 999)
            std::cerr << "original equations " << i - original.eq_offset + 1 << ", exact rank "
                      << basis.rank << '\n';
    }
    output.original_rank = basis.rank;
    std::vector<std::vector<bool>> active;
    for (const auto block : original.blocks)
        active.emplace_back(block.size, true);
    // Part R2：只有对角表达式在当前精确等式空间中恒为零时，才删除坐标。
    // 在删坐标之前，把整行（含全部原坐标）加入等式，保留双向等价性。
    bool changed = true;
    while (changed) {
        changed = false;
        ++output.rounds;
        for (size_t k = 0; k < original.blocks.size(); ++k) {
            auto block = original.blocks[k];
            for (int i = 0; i < block.size; ++i) {
                if (!active[k][i])
                    continue;
                auto diagonal = basis.reduce(rows[block.offset + i * block.size + i]);
                if (!diagonal.remainder.terms.empty())
                    continue;
                if (diagonal.remainder.constant < 0)
                    throw std::runtime_error("exact negative constant PSD diagonal");
                if (diagonal.remainder.constant != 0)
                    continue;
                if (!first_step)
                    proof << ',';
                first_step = false;
                proof << "{\"kind\":\"remove\",\"block\":" << k << ",\"coordinate\":" << i
                      << ",\"factors\":";
                json_factors(proof, diagonal.factors);
                proof << '}';
                for (int j = 0; j < block.size; ++j)
                    basis.insert(rows[block.offset + i * block.size + j],
                                 block.offset + i * block.size + j, proof, first_step);
                active[k][i] = false;
                ++output.removed_coordinates;
                changed = true;
            }
        }
        std::cerr << "face round " << output.rounds << ", removed coordinates "
                  << output.removed_coordinates << ", exact rank " << basis.rank << '\n';
    }
    output.final_rank = basis.rank;
    // Part R3：w = p + T z，z 直接选择未成为主元的原变量。
    output.reconstruction.resize(original.n);
    for (int j = 0; j < original.n; ++j) {
        if (!basis.rows[j]) {
            output.reconstruction[j].terms[int(output.free_indices.size())] = 1;
            output.free_indices.push_back(j);
        } else {
            Affine a = *basis.rows[j];
            a.terms.erase(j);
            output.reconstruction[j] = substitute(a, output.reconstruction);
            output.reconstruction[j].scale(-1);
        }
    }
    auto &reduced = output.model;
    reduced.n = int(output.free_indices.size());
    if (reduced.n == 0)
        throw std::runtime_error(
            "constant reduced model requires separate constant-feasibility handling");
    for (size_t k = 0; k < original.blocks.size(); ++k) {
        std::vector<int> indices;
        for (int i = 0; i < original.blocks[k].size; ++i)
            if (active[k][i])
                indices.push_back(i);
        output.retained.push_back(indices);
        if (indices.empty())
            continue;
        auto block = original.blocks[k];
        reduced.blocks.push_back({int(indices.size()), int(reduced.b.size())});
        for (int i : indices)
            for (int j : indices)
                append_row(reduced, substitute(rows[block.offset + i * block.size + j],
                                               output.reconstruction));
    }
    reduced.eq_offset = reduced.rows = int(reduced.b.size());
    Affine objective;
    objective.constant = original.c0;
    for (int j = 0; j < original.n; ++j)
        if (original.c[j] != 0)
            objective.terms[j] = original.c[j];
    objective = substitute(objective, output.reconstruction);
    reduced.c0 = objective.constant;
    reduced.c.resize(reduced.n);
    for (auto &[j, v] : objective.terms)
        reduced.c[j] = v;
    proof << "],\"free_indices\":[";
    for (size_t j = 0; j < output.free_indices.size(); ++j) {
        if (j)
            proof << ',';
        proof << output.free_indices[j];
    }
    proof << "],\"retained_coordinates\":[";
    for (size_t k = 0; k < output.retained.size(); ++k) {
        if (k)
            proof << ',';
        proof << '[';
        for (size_t i = 0; i < output.retained[k].size(); ++i) {
            if (i)
                proof << ',';
            proof << output.retained[k][i];
        }
        proof << ']';
    }
    proof << "],\"reconstruction\":[";
    for (size_t j = 0; j < output.reconstruction.size(); ++j) {
        if (j)
            proof << ',';
        json_affine(proof, output.reconstruction[j]);
    }
    proof << "]}";
    if (!proof)
        throw std::runtime_error("reduction certificate write failed");
    return output;
}
} // namespace lxz
