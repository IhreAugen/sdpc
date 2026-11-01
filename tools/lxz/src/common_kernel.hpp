#pragma once
#include "reduction.hpp"

namespace lxz {
// Part K1：寻找全部仿射系数矩阵的共同核，不使用浮点阈值或当前数值解。
// 每个 F_ij(z) 的每个系数给出一个关于核向量 u 的精确齐次方程。
inline Model common_kernel_reduce(const Model &original, const std::string &proof_path) {
    auto rows = model_rows(original);
    Model out;
    out.n = original.n;
    out.c = original.c;
    out.c0 = original.c0;
    std::ofstream proof(proof_path);
    if (!proof)
        throw std::runtime_error("cannot write common-kernel certificate");
    proof << "{\"format\":\"LXZ_COMMON_KERNEL_1\",\"blocks\":[";
    for (size_t k = 0; k < original.blocks.size(); ++k) {
        const auto block = original.blocks[k];
        ExactBasis row_space(block.size);
        auto extend = [&](Affine row) {
            auto reduced = row_space.reduce(std::move(row)).remainder;
            if (reduced.terms.empty())
                return;
            int pivot = reduced.terms.rbegin()->first;
            Q scale = reduced.terms.at(pivot);
            reduced.scale(Q(1) / scale);
            row_space.rows[pivot] = std::move(reduced);
            ++row_space.rank;
        };
        // One exact evaluation proposes the common row space. It supplies
        // only rows in the true coefficient span; it is never a rank oracle.
        // The complete affine identities below must prove the proposal.
        for (int i = 0; i < block.size; ++i) {
            Affine evaluated;
            for (int j = 0; j < block.size; ++j) {
                const auto &cell = rows[block.offset + i * block.size + j];
                Q value = cell.constant;
                for (const auto &[variable, coefficient] : cell.terms)
                    value += coefficient * Q(variable % 17 - 8);
                if (value != 0)
                    evaluated.terms[j] = std::move(value);
            }
            extend(std::move(evaluated));
        }
        int sampled_rank = row_space.rank, passes = 0, extra_rows = 0;
        while (true) {
            ++passes;
            std::vector<int> pivots;
            std::vector<Affine> lift;
            for (int j = 0; j < block.size; ++j) {
                if (!row_space.rows[j])
                    continue;
                Affine rest = *row_space.rows[j];
                rest.terms.erase(j);
                rest = row_space.reduce(rest).remainder;
                rest.terms[j] = 1;
                pivots.push_back(j);
                lift.push_back(std::move(rest));
            }
            int previous_rank = row_space.rank;
            bool complete = true;
            // Check F[:,j] = sum_a F[:,I[a]] A[j,a] as AFFINE identities.
            // The pivot columns satisfy them by construction. Symmetry then
            // gives F=A F[I,I] A^T. No sampled or floating-point acceptance.
            for (int j = 0; j < block.size; ++j) {
                if (std::binary_search(pivots.begin(), pivots.end(), j))
                    continue;
                for (int i = 0; i < block.size; ++i) {
                    Affine difference = rows[block.offset + i * block.size + j];
                    for (size_t a = 0; a < pivots.size(); ++a) {
                        auto coefficient = lift[a].terms.find(j);
                        if (coefficient != lift[a].terms.end())
                            difference.add(rows[block.offset + i * block.size + pivots[a]],
                                           -coefficient->second);
                    }
                    difference.clean();
                    if (difference.constant == 0 && difference.terms.empty())
                        continue;
                    complete = false;
                    int variable = difference.constant != 0 ? -1 : difference.terms.begin()->first;
                    Affine coefficient_row;
                    for (int q = 0; q < block.size; ++q) {
                        const auto &cell = rows[block.offset + i * block.size + q];
                        if (variable < 0) {
                            if (cell.constant != 0)
                                coefficient_row.terms[q] = cell.constant;
                        } else {
                            auto v = cell.terms.find(variable);
                            if (v != cell.terms.end())
                                coefficient_row.terms[q] = v->second;
                        }
                    }
                    extend(std::move(coefficient_row));
                    ++extra_rows;
                }
            }
            if (complete)
                break;
            if (row_space.rank == previous_rank)
                throw std::runtime_error("common-kernel identity failed without an independent row");
        }
        std::cerr << "exact proposal rank " << sampled_rank << ", final rank " << row_space.rank
                  << ", affine identity passes " << passes << ", extra coefficient rows "
                  << extra_rows << '\n';
        std::vector<int> indices;
        std::vector<Affine> rref;
        for (int j = 0; j < block.size; ++j)
            if (row_space.rows[j]) {
                Affine rest = *row_space.rows[j];
                rest.terms.erase(j);
                rest = row_space.reduce(rest).remainder;
                rest.terms[j] = 1;
                indices.push_back(j);
                rref.push_back(std::move(rest));
            }
        std::cerr << "common-kernel block " << k << ": " << block.size << " -> " << indices.size()
                  << '\n';
        if (k)
            proof << ',';
        proof << "{\"indices\":[";
        for (size_t j = 0; j < indices.size(); ++j) {
            if (j)
                proof << ',';
            proof << indices[j];
        }
        // Part K2：A[I,:]=I 且 F=A F[I,I] A^T；只保存精确有理提升矩阵。
        proof << "],\"lift\":[";
        for (int i = 0; i < block.size; ++i) {
            if (i)
                proof << ',';
            proof << '[';
            for (size_t a = 0; a < indices.size(); ++a) {
                if (a)
                    proof << ',';
                auto it = rref[a].terms.find(i);
                proof << '\"' << (it == rref[a].terms.end() ? Q(0) : it->second) << '\"';
            }
            proof << ']';
        }
        proof << "]}";
        if (indices.empty())
            continue;
        out.blocks.push_back({int(indices.size()), int(out.b.size())});
        for (int i : indices)
            for (int j : indices)
                append_row(out, rows[block.offset + i * block.size + j]);
    }
    out.eq_offset = int(out.b.size());
    for (int i = original.eq_offset; i < original.rows; ++i)
        append_row(out, rows[i]);
    out.rows = int(out.b.size());
    proof << "]}";
    if (!proof)
        throw std::runtime_error("common-kernel proof write failed");
    return out;
}
} // namespace lxz
