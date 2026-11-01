#pragma once
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace lxz {
using Q = mpq_class;
inline Q rational(std::string s) {
    // Part A：十进制和科学记数先转为有理数，不经过 double。
    auto slash = s.find('/');
    if (slash != std::string::npos) {
        Q a = rational(s.substr(0, slash)), b = rational(s.substr(slash + 1));
        if (b == 0)
            throw std::runtime_error("zero denominator");
        return Q(a / b);
    }
    auto e = s.find_first_of("eE");
    int exponent = 0;
    if (e != std::string::npos) {
        exponent = std::stoi(s.substr(e + 1));
        s.resize(e);
    }
    auto dot = s.find('.');
    if (dot != std::string::npos) {
        exponent -= int(s.size() - dot - 1);
        s.erase(dot, 1);
    }
    if (s.empty() || s == "+" || s == "-")
        throw std::runtime_error("invalid number");
    mpz_class num(s, 10), den = 1, p;
    if (std::abs(exponent) > 100000)
        throw std::runtime_error("exponent too large");
    mpz_ui_pow_ui(p.get_mpz_t(), 10, std::abs(exponent));
    if (exponent < 0)
        den = p;
    else
        num *= p;
    Q q(num, den);
    q.canonicalize();
    return q;
}
inline std::string read_text(const std::filesystem::path &p) {
    std::ifstream f(p);
    if (!f)
        throw std::runtime_error("cannot read " + p.string());
    return {std::istreambuf_iterator<char>(f), {}};
}

struct Affine {
    Q constant = 0;
    std::map<int, Q> terms;
    void clean() {
        for (auto it = terms.begin(); it != terms.end();) {
            if (it->second == 0)
                it = terms.erase(it);
            else
                ++it;
        }
    }
    Affine &add(const Affine &b, const Q &factor = 1) {
        constant += factor * b.constant;
        for (const auto &[j, v] : b.terms)
            terms[j] += factor * v;
        clean();
        return *this;
    }
    Affine &scale(const Q &a) {
        constant *= a;
        for (auto &[j, v] : terms)
            v *= a;
        clean();
        return *this;
    }
    bool operator==(const Affine &b) const {
        return constant == b.constant && terms == b.terms;
    }
};

// Part B：只接受算术、参数、w[k]、列表和等式；不执行输入文件中的代码。
class Parser {
    std::string s;
    size_t at = 0;
    const std::map<std::string, Q> &params;
    void white() {
        while (at < s.size() && std::isspace(static_cast<unsigned char>(s[at])))
            ++at;
    }
    bool starts(const std::string &x) {
        white();
        return s.compare(at, x.size(), x) == 0;
    }
    Affine atom() {
        white();
        if (take('(')) {
            auto x = expr();
            expect(')');
            return x;
        }
        if (starts("w[")) {
            at += 2;
            white();
            size_t begin = at;
            while (at < s.size() && std::isdigit(static_cast<unsigned char>(s[at])))
                ++at;
            if (begin == at)
                fail("expected nonnegative w index");
            int j = std::stoi(s.substr(begin, at - begin));
            expect(']');
            max_index = std::max(max_index, j);
            Affine a;
            a.terms[j] = 1;
            return a;
        }
        if (at < s.size() && (std::isdigit(static_cast<unsigned char>(s[at])) || s[at] == '.')) {
            size_t begin = at;
            while (at < s.size() &&
                   (std::isdigit(static_cast<unsigned char>(s[at])) || s[at] == '.'))
                ++at;
            if (at < s.size() && (s[at] == 'e' || s[at] == 'E')) {
                ++at;
                if (at < s.size() && (s[at] == '+' || s[at] == '-'))
                    ++at;
                while (at < s.size() && std::isdigit(static_cast<unsigned char>(s[at])))
                    ++at;
            }
            Affine a;
            a.constant = rational(s.substr(begin, at - begin));
            return a;
        }
        for (const auto &name : {std::string("λ"), std::string("h")})
            if (starts(name)) {
                at += name.size();
                auto it = params.find(name);
                if (it == params.end())
                    fail("missing parameter " + name);
                Affine a;
                a.constant = it->second;
                return a;
            }
        fail("unsupported token");
        return {};
    }
    Affine power() {
        auto a = atom();
        if (take('^')) {
            auto exponent = unary();
            if (!exponent.terms.empty() || exponent.constant.get_den() != 1 ||
                abs(exponent.constant) > 10000)
                fail("only bounded integer powers are supported");
            long k = exponent.constant.get_num().get_si();
            if (k == 0) {
                Affine one;
                one.constant = 1;
                return one;
            }
            if (k == 1)
                return a;
            if (!a.terms.empty())
                fail("nonlinear variable power");
            if (k < 0 && a.constant == 0)
                fail("zero to negative power");
            mpz_class num, den;
            mpz_pow_ui(num.get_mpz_t(), a.constant.get_num().get_mpz_t(), std::abs(k));
            mpz_pow_ui(den.get_mpz_t(), a.constant.get_den().get_mpz_t(), std::abs(k));
            a.constant = k < 0 ? Q(den, num) : Q(num, den);
            a.constant.canonicalize();
        }
        return a;
    }
    Affine unary() {
        if (take('+'))
            return unary();
        if (take('-')) {
            auto a = unary();
            return a.scale(-1);
        }
        return power();
    }
    Affine product() {
        auto a = unary();
        while (true) {
            if (take('*')) {
                auto b = unary();
                if (!a.terms.empty() && !b.terms.empty())
                    fail("nonlinear product");
                if (b.terms.empty())
                    a.scale(b.constant);
                else {
                    b.scale(a.constant);
                    a = std::move(b);
                }
            } else if (take('/')) {
                auto b = unary();
                if (!b.terms.empty() || b.constant == 0)
                    fail("nonconstant or zero divisor");
                a.scale(Q(1) / b.constant);
            } else
                break;
        }
        return a;
    }

  public:
    int max_index = -1;
    Parser(std::string text, const std::map<std::string, Q> &p) : s(std::move(text)), params(p) {}
    [[noreturn]] void fail(const std::string &message) {
        throw std::runtime_error(message + " at byte " + std::to_string(at) + " near " +
                                 s.substr(at, 60));
    }
    bool take(char c) {
        white();
        if (at < s.size() && s[at] == c) {
            ++at;
            return true;
        }
        return false;
    }
    void expect(char c) {
        if (!take(c))
            fail(std::string("expected ") + c);
    }
    void end() {
        white();
        if (at != s.size())
            fail("unexpected trailing input");
    }
    Affine expr() {
        auto a = product();
        while (true) {
            if (take('+'))
                a.add(product());
            else if (take('-'))
                a.add(product(), -1);
            else
                break;
        }
        return a;
    }
    Affine equation() {
        auto a = expr();
        expect('=');
        expect('=');
        a.add(expr(), -1);
        return a;
    }
};

struct Entry {
    int row, col;
    Q value;
};
struct Block {
    int size, offset;
};
struct Model {
    int n = 0, rows = 0, eq_offset = 0, original_eq = 0, duplicate_eq = 0, zero_eq = 0;
    std::vector<Block> blocks;
    std::vector<Entry> entries;
    std::vector<Q> b, c;
    Q c0 = 0;
};
inline std::string canonical_equation(Affine &a) {
    Q pivot = !a.terms.empty() ? a.terms.begin()->second : a.constant;
    if (pivot == 0)
        return "ZERO";
    a.scale(Q(1) / pivot);
    std::ostringstream o;
    o << a.constant;
    for (auto &[j, v] : a.terms)
        o << ';' << j << ':' << v;
    return o.str();
}
inline void append_row(Model &m, const Affine &a) {
    int row = int(m.b.size());
    m.b.push_back(a.constant);
    for (const auto &[j, v] : a.terms) {
        m.entries.push_back({row, j, v});
        m.n = std::max(m.n, j + 1);
    }
}
inline Model import_directory(const std::filesystem::path &dir,
                              const std::map<std::string, Q> &params, bool dedup = true) {
    Model m;
    Parser p(read_text(dir / "mtest.txt"), params);
    p.expect('{');
    if (!p.take('}'))
        do {
            p.expect('{');
            std::vector<std::vector<Affine>> cells;
            if (!p.take('}'))
                do {
                    p.expect('{');
                    std::vector<Affine> row;
                    if (!p.take('}'))
                        do {
                            row.push_back(p.expr());
                        } while (p.take(','));
                    else
                        p.fail("empty row");
                    p.expect('}');
                    cells.push_back(std::move(row));
                } while (p.take(','));
            else
                p.fail("empty PSD block");
            p.expect('}');
            int n = int(cells.size());
            for (const auto &row : cells)
                if (int(row.size()) != n)
                    p.fail("nonsquare PSD block");
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < i; ++j)
                    if (!(cells[i][j] == cells[j][i]))
                        p.fail("matrix is not exactly symmetric after parameter substitution");
            m.blocks.push_back({n, int(m.b.size())});
            // 完整矩阵展开：非对角元在 Frobenius 内积中自然计数两次。
            for (auto &row : cells)
                for (auto &a : row)
                    append_row(m, a);
        } while (p.take(','));
    else
        p.fail("no PSD blocks");
    p.expect('}');
    p.end();
    m.eq_offset = int(m.b.size());
    Parser e(read_text(dir / "ctest.txt"), params);
    e.expect('{');
    std::unordered_set<std::string> seen;
    if (!e.take('}')) {
        do {
            Affine a = e.equation();
            ++m.original_eq;
            auto key = canonical_equation(a);
            if (key == "ZERO") {
                ++m.zero_eq;
                continue;
            }
            if (a.terms.empty())
                e.fail("inconsistent constant equality");
            // 仅移除精确有理数倍相同的等式；不声称计算了等式秩。
            if (dedup && !seen.insert(key).second) {
                ++m.duplicate_eq;
                continue;
            }
            append_row(m, a);
        } while (e.take(','));
        e.expect('}');
    }
    e.end();
    Affine obj;
    if (std::filesystem::exists(dir / "target.txt")) {
        Parser t(read_text(dir / "target.txt"), params);
        obj = t.expr();
        t.end();
    } else
        obj.terms[0] = 1;
    for (const auto &[j, v] : obj.terms)
        m.n = std::max(m.n, j + 1);
    if (std::filesystem::exists(dir / "vtest.txt")) {
        Parser v(read_text(dir / "vtest.txt"), params);
        v.expect('{');
        int expected = 0;
        do {
            auto a = v.expr();
            if (a.constant != 0 || a.terms.size() != 1 || a.terms.begin()->first != expected ||
                a.terms.begin()->second != 1) {
                v.fail("vtest must list consecutive w[0],w[1],...");
            }
            ++expected;
        } while (v.take(','));
        v.expect('}');
        v.end();
        m.n = std::max(m.n, expected);
    } else if (std::filesystem::exists(dir / "var.txt")) {
        // 原始随附脚本使用 n=int(var.txt)-1；同时校验引用范围。
        int declared = std::stoi(read_text(dir / "var.txt")) - 1;
        if (declared < m.n)
            throw std::runtime_error("var.txt smaller than referenced indices");
        m.n = declared;
    }
    m.c.resize(m.n);
    m.c0 = obj.constant;
    for (const auto &[j, v] : obj.terms)
        m.c[j] = v;
    m.rows = int(m.b.size());
    return m;
}
inline void save_model(const Model &m, const std::string &path) {
    std::ofstream f(path);
    if (!f)
        throw std::runtime_error("cannot write " + path);
    f << "LXZSDP 1\n"
      << m.n << ' ' << m.rows << ' ' << m.blocks.size() << ' ' << m.eq_offset << ' '
      << m.entries.size() << '\n';
    for (auto b : m.blocks)
        f << b.size << ' ' << b.offset << '\n';
    f << m.c0 << '\n';
    for (auto &v : m.c)
        f << v << ' ';
    f << '\n';
    for (auto &v : m.b)
        f << v << ' ';
    f << '\n';
    for (auto &e : m.entries)
        f << e.row << ' ' << e.col << ' ' << e.value << '\n';
    if (!f)
        throw std::runtime_error("write failed " + path);
}
inline Model load_model(const std::string &path) {
    std::ifstream f(path);
    if (!f)
        throw std::runtime_error("cannot read " + path);
    std::string magic;
    int version;
    Model m;
    size_t blocks, nnz;
    f >> magic >> version;
    if (magic != "LXZSDP" || version != 1)
        throw std::runtime_error("bad model header");
    f >> m.n >> m.rows >> blocks >> m.eq_offset >> nnz;
    if (m.n < 1 || m.rows < 1 || blocks > 100000 || m.eq_offset > m.rows || m.eq_offset < 0)
        throw std::runtime_error("invalid model dimensions");
    int offset = 0;
    for (size_t k = 0; k < blocks; ++k) {
        Block b;
        f >> b.size >> b.offset;
        if (b.size <= 0 || b.offset != offset)
            throw std::runtime_error("invalid block");
        offset += b.size * b.size;
        m.blocks.push_back(b);
    }
    if (offset != m.eq_offset)
        throw std::runtime_error("invalid equality offset");
    f >> m.c0;
    m.c.resize(m.n);
    m.b.resize(m.rows);
    for (auto &v : m.c)
        f >> v;
    for (auto &v : m.b)
        f >> v;
    m.entries.resize(nnz);
    for (auto &e : m.entries) {
        f >> e.row >> e.col >> e.value;
        if (e.row < 0 || e.row >= m.rows || e.col < 0 || e.col >= m.n)
            throw std::runtime_error("entry outside model dimensions");
    }
    if (!f)
        throw std::runtime_error("truncated model");
    f >> std::ws;
    if (!f.eof())
        throw std::runtime_error("trailing model data");
    return m;
}
inline std::string model_info(const Model &m) {
    std::ostringstream o;
    o << "{\"variables\":" << m.n << ",\"matrix_entries\":" << m.eq_offset
      << ",\"equations_input\":" << m.original_eq << ",\"equations_kept\":" << m.rows - m.eq_offset
      << ",\"exact_scalar_duplicates_removed\":" << m.duplicate_eq
      << ",\"zero_equations_removed\":" << m.zero_eq << ",\"operator_nnz\":" << m.entries.size()
      << ",\"block_sizes\":[";
    for (size_t k = 0; k < m.blocks.size(); ++k) {
        if (k)
            o << ',';
        o << m.blocks[k].size;
    }
    o << "],\"objective_constant\":\"" << m.c0 << "\",\"objective_terms\":{";
    bool first = true;
    for (int j = 0; j < m.n; ++j)
        if (m.c[j] != 0) {
            if (!first)
                o << ',';
            first = false;
            o << '\"' << j << "\":\"" << m.c[j] << '\"';
        }
    o << "}}";
    return o.str();
}
} // namespace lxz
