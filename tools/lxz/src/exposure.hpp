#pragma once
#include "reduction.hpp"
#include <unordered_map>

namespace lxz {
// Positive rank-one weights prove sum_b tr(W_b F_b)=0 identically.
// PSD then implies F_b u=0 for every supplied vector, so appending these
// linear equations preserves the entire feasible set and objective.
inline Model expose_face(const Model &original, const std::string &path) {
    std::ifstream input(path);
    std::string magic;
    int version, count;
    input >> magic >> version >> count;
    if (magic != "LXZEXPOSE" || version != 1 || count < 1)
        throw std::runtime_error("invalid exposing certificate header");
    auto rows = model_rows(original);
    Affine identity;
    std::vector<std::pair<int, std::vector<Q>>> vectors;
    for (int t = 0; t < count; ++t) {
        int k;
        Q weight;
        input >> k >> weight;
        if (k < 0 || size_t(k) >= original.blocks.size() || weight <= 0)
            throw std::runtime_error("invalid exposing block or positive weight");
        auto block = original.blocks[k];
        std::vector<Q> u(block.size);
        bool nonzero = false;
        for (auto &value : u) {
            input >> value;
            nonzero |= value != 0;
        }
        if (!input || !nonzero)
            throw std::runtime_error("invalid exposing vector");
        for (int i = 0; i < block.size; ++i)
            if (u[i] != 0)
                for (int j = 0; j < block.size; ++j)
                    if (u[j] != 0)
                        identity.add(rows[block.offset + i * block.size + j], weight * u[i] * u[j]);
        vectors.emplace_back(k, std::move(u));
    }
    input >> std::ws;
    if (!input.eof() || identity.constant != 0 || !identity.terms.empty())
        throw std::runtime_error("exposing affine identity is not exactly zero");
    Model result = original;
    for (const auto &[k, u] : vectors) {
        auto block = original.blocks[k];
        for (int i = 0; i < block.size; ++i) {
            Affine equation;
            for (int j = 0; j < block.size; ++j)
                if (u[j] != 0)
                    equation.add(rows[block.offset + i * block.size + j], u[j]);
            append_row(result, equation);
        }
    }
    result.rows = int(result.b.size());
    return result;
}

// Search supplied rational directions for zero or opposite quadratic forms.
// The returned witness is checked again by expose_face and the independent
// Fraction verifier; a missing witness never changes the SDP.
inline bool search_exposure(const Model &model, const std::string &candidates,
                            const std::string &certificate) {
    struct Direction {
        int block;
        Q pivot;
        std::vector<std::pair<int, Q>> entries;
    };
    std::ifstream input(candidates);
    std::string magic;
    int version, count;
    input >> magic >> version >> count;
    if (magic != "LXZVECTORS" || version != 1 || count < 0)
        throw std::runtime_error("invalid exact search directions");
    auto rows = model_rows(model);
    std::unordered_map<std::string, Direction> seen;
    auto publish = [&](const std::vector<std::pair<Q, Direction>> &terms) {
        std::ofstream out(certificate);
        out << "LXZEXPOSE 1\n" << terms.size() << '\n';
        for (const auto &[weight, direction] : terms) {
            out << direction.block << ' ' << weight;
            size_t at = 0;
            for (int i = 0; i < model.blocks[direction.block].size; ++i) {
                out << ' ';
                if (at < direction.entries.size() && direction.entries[at].first == i)
                    out << direction.entries[at++].second;
                else
                    out << '0';
            }
            out << '\n';
        }
        if (!out)
            throw std::runtime_error("cannot write exact exposing certificate");
    };
    for (int t = 0; t < count; ++t) {
        int k, size;
        input >> k >> size;
        if (k < 0 || size_t(k) >= model.blocks.size() || size < 1 || size > model.blocks[k].size)
            throw std::runtime_error("invalid sparse search direction");
        Direction direction{k, Q(0), {}};
        int previous = -1;
        for (int i = 0; i < size; ++i) {
            int coordinate;
            Q value;
            input >> coordinate >> value;
            if (!input || coordinate <= previous || coordinate >= model.blocks[k].size || value == 0)
                throw std::runtime_error("invalid sparse search entry");
            previous = coordinate;
            direction.entries.emplace_back(coordinate, std::move(value));
        }
        const auto block = model.blocks[k];
        Affine form;
        for (const auto &[i, a] : direction.entries)
            for (const auto &[j, b] : direction.entries)
                form.add(rows[block.offset + i * block.size + j], a * b);
        if (form.constant == 0 && form.terms.empty()) {
            publish({{Q(1), direction}});
            return true;
        }
        direction.pivot = form.constant != 0 ? form.constant : form.terms.begin()->second;
        auto key = canonical_equation(form);
        auto found = seen.find(key);
        if (found == seen.end()) {
            seen.emplace(std::move(key), std::move(direction));
        } else if (found->second.pivot * direction.pivot < 0) {
            Q a = found->second.pivot < 0 ? Q(-found->second.pivot) : found->second.pivot;
            Q b = direction.pivot < 0 ? Q(-direction.pivot) : direction.pivot;
            publish({{Q(b / (a + b)), found->second}, {Q(a / (a + b)), direction}});
            return true;
        }
    }
    return false;
}
} // namespace lxz
