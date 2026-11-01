#pragma once
#include "reduction.hpp"
#include "candidate_io.hpp"

namespace lxz {
// Part C1：对有理矩阵使用整数 Bareiss 消元检查严格正定性。
// 先清公共分母；所有除法都检查整除，正主元即 Sylvester 判据。
inline void exact_positive_definite(const std::vector<Q> &a, int n) {
    mpz_class denominator = 1;
    for (const auto &v : a)
        mpz_lcm(denominator.get_mpz_t(), denominator.get_mpz_t(), v.get_den().get_mpz_t());
    std::vector<mpz_class> m(n * n);
    for (int i = 0; i < n * n; ++i)
        m[i] = a[i].get_num() * (denominator / a[i].get_den());
    mpz_class previous = 1;
    for (int k = 0; k < n; ++k) {
        mpz_class pivot = m[k * n + k];
        if (pivot <= 0)
            throw std::runtime_error("rational matrix failed strict positive definiteness");
        for (int i = k + 1; i < n; ++i)
            for (int j = i; j < n; ++j) {
                mpz_class value = pivot * m[i * n + j] - m[i * n + k] * m[j * n + k];
                if (!mpz_divisible_p(value.get_mpz_t(), previous.get_mpz_t()))
                    throw std::runtime_error("nonexact Bareiss division");
                mpz_divexact(value.get_mpz_t(), value.get_mpz_t(), previous.get_mpz_t());
                m[i * n + j] = m[j * n + i] = std::move(value);
            }
        previous = std::move(pivot);
    }
}
struct DualCell {
    int block, i, j;
    Affine column;
};
struct DualBasisStep {
    int pivot, cell;
    Q divisor;
    std::vector<std::pair<int, Q>> factors;
};
inline std::vector<std::vector<Q>> exact_dual_correct(const Model &m, std::vector<std::vector<Q>> s,
                                                      int sign) {
    auto rows = model_rows(m);
    std::vector<DualCell> cells;
    for (size_t k = 0; k < m.blocks.size(); ++k) {
        auto b = m.blocks[k];
        for (int i = 0; i < b.size; ++i)
            for (int j = i; j < b.size; ++j) {
                Affine a = rows[b.offset + i * b.size + j];
                a.constant = 0;
                a.scale(i == j ? Q(1) : Q(2));
                if (!a.terms.empty())
                    cells.push_back({int(k), i, j, std::move(a)});
            }
    }
    std::vector<int> order(cells.size());
    for (size_t i = 0; i < order.size(); ++i)
        order[i] = int(i);
    std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
        return cells[i].column.terms.size() < cells[j].column.terms.size();
    });
    ExactBasis basis(m.n);
    std::vector<DualBasisStep> steps;
    for (int index : order) {
        auto result = basis.reduce(cells[index].column);
        if (result.remainder.terms.empty())
            continue;
        int pivot = result.remainder.terms.rbegin()->first;
        Q divisor = result.remainder.terms.at(pivot);
        result.remainder.scale(Q(1) / divisor);
        basis.rows[pivot] = std::move(result.remainder);
        ++basis.rank;
        steps.push_back({pivot, index, divisor, std::move(result.factors)});
        if (basis.rank == m.n)
            break;
    }
    Affine residual;
    for (int j = 0; j < m.n; ++j)
        if (m.c[j] != 0)
            residual.terms[j] = sign * m.c[j];
    for (const auto &cell : cells) {
        const auto b = m.blocks[cell.block];
        residual.add(cell.column, -s[cell.block][cell.i * b.size + cell.j]);
    }
    auto solved = basis.reduce(residual);
    if (!solved.remainder.terms.empty())
        throw std::runtime_error("dual stationarity residual outside exact coefficient span");
    std::vector<Q> weights(m.n, Q(0));
    for (const auto &[j, v] : solved.factors)
        weights[j] += v;
    // Part C2：按消元构造的逆序，将基向量系数还原为选定对偶矩阵元的校正。
    for (auto it = steps.rbegin(); it != steps.rend(); ++it) {
        Q value = weights[it->pivot] / it->divisor;
        weights[it->pivot] = 0;
        const auto &cell = cells[it->cell];
        int n = m.blocks[cell.block].size;
        s[cell.block][cell.i * n + cell.j] += value;
        if (cell.i != cell.j)
            s[cell.block][cell.j * n + cell.i] += value;
        for (const auto &[pivot, factor] : it->factors)
            weights[pivot] -= value * factor;
    }
    for (auto &v : weights)
        if (v != 0)
            throw std::runtime_error("unresolved dual correction weight");
    Affine check;
    for (int j = 0; j < m.n; ++j)
        if (m.c[j] != 0)
            check.terms[j] = sign * m.c[j];
    for (const auto &cell : cells) {
        int n = m.blocks[cell.block].size;
        check.add(cell.column, -s[cell.block][cell.i * n + cell.j]);
    }
    if (!check.terms.empty())
        throw std::runtime_error("exact dual stationarity correction failed");
    return s;
}
inline std::string decimal_outward(const Q &value, int digits, bool lower) {
    mpz_class scale;
    mpz_ui_pow_ui(scale.get_mpz_t(), 10, digits);
    mpz_class numerator = value.get_num() * scale, integer;
    if (lower)
        mpz_fdiv_q(integer.get_mpz_t(), numerator.get_mpz_t(), value.get_den().get_mpz_t());
    else
        mpz_cdiv_q(integer.get_mpz_t(), numerator.get_mpz_t(), value.get_den().get_mpz_t());
    bool negative = integer < 0;
    if (negative)
        integer = -integer;
    std::string text = integer.get_str();
    if (text.size() <= size_t(digits))
        text = std::string(digits + 1 - text.size(), '0') + text;
    text.insert(text.size() - digits, 1, '.');
    return (negative ? "-" : "") + text;
}
inline std::string certify_iterate(const Model &m, const std::string &iterate,
                                   const std::string &candidate_path, const std::string &bound,
                                   const std::string &tolerance) {
    if (m.eq_offset != m.rows)
        throw std::runtime_error("certificate requires equality-eliminated model");
    int sign = bound == "lower" ? 1 : -1;
    auto text = read_text(iterate);
    auto xs = iterate_array(text, "x"), ys = iterate_array(text, "y");
    if (xs.size() != size_t(m.n) || ys.size() != size_t(m.eq_offset))
        throw std::runtime_error("wrong candidate dimensions");
    std::vector<Q> x;
    for (const auto &v : xs)
        x.push_back(rational(v));
    auto rows = model_rows(m);
    std::vector<std::vector<Q>> f, s;
    size_t at = 0;
    for (auto b : m.blocks) {
        std::vector<Q> fv(b.size * b.size), sv(b.size * b.size);
        for (int i = 0; i < b.size * b.size; ++i) {
            const auto &r = rows[b.offset + i];
            fv[i] = r.constant;
            for (const auto &[j, v] : r.terms)
                fv[i] += v * x[j];
            sv[i] = -rational(ys[at++]);
        }
        for (int i = 0; i < b.size; ++i)
            for (int j = 0; j < i; ++j)
                if (fv[i * b.size + j] != fv[j * b.size + i] ||
                    sv[i * b.size + j] != sv[j * b.size + i])
                    throw std::runtime_error("nonsymmetric rational candidate");
        exact_positive_definite(fv, b.size);
        f.push_back(std::move(fv));
        s.push_back(std::move(sv));
    }
    s = exact_dual_correct(m, std::move(s), sign);
    for (size_t k = 0; k < s.size(); ++k)
        exact_positive_definite(s[k], m.blocks[k].size);
    Q primal = sign * m.c0, dual = sign * m.c0;
    for (int j = 0; j < m.n; ++j)
        primal += sign * m.c[j] * x[j];
    for (size_t k = 0; k < m.blocks.size(); ++k) {
        auto b = m.blocks[k];
        for (int i = 0; i < b.size * b.size; ++i)
            dual -= m.b[b.offset + i] * s[k][i];
    }
    Q width = primal - dual;
    if (width < 0)
        throw std::runtime_error("exact weak duality violated");
    Q lo = bound == "lower" ? dual : Q(-primal), hi = bound == "lower" ? primal : Q(-dual);
    std::ofstream out(candidate_path);
    out << "{\"x\":[";
    for (size_t j = 0; j < x.size(); ++j) {
        if (j)
            out << ',';
        out << '\"' << x[j] << '\"';
    }
    out << "],\"y\":[";
    bool first = true;
    for (const auto &b : s)
        for (const auto &v : b) {
            if (!first)
                out << ',';
            first = false;
            out << '\"' << Q(-v) << '\"';
        }
    out << "]}";
    if (!out)
        throw std::runtime_error("cannot write exact rational candidate");
    std::ostringstream result;
    result << "{\"status\":\"exact_feasible_primal_dual\",\"bound\":\"" << bound
           << "\",\"stationarity\":\"exactly_zero\",\"primal_cone\":\"exact_positive_definite\","
              "\"dual_cone\":\"exact_positive_definite\",\"lower_exact\":\""
           << lo << "\",\"upper_exact\":\"" << hi << "\",\"width_exact\":\"" << width
           << "\",\"lower_outward_decimal\":\"" << decimal_outward(lo, 120, true)
           << "\",\"upper_outward_decimal\":\"" << decimal_outward(hi, 120, false)
           << "\",\"tolerance\":\"" << tolerance
           << "\",\"target_met\":" << (width < rational(tolerance) ? "true" : "false")
           << ",\"certified_for_reduced_model\":true}";
    return result.str();
}
} // namespace lxz
