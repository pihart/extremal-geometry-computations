// Scan the published Hermite-11 survivor SQLite archive in exact arithmetic.
// Compile: c++ -std=c++17 -O3 continuation-rank9-scan.cpp -lsqlite3 -o /tmp/r9scan
// Run: /tmp/r9scan DATABASE 1000 > /tmp/r9-survivors.tsv
#include <sqlite3.h>
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

using Integer = __int128;
using Gram = std::array<std::array<Integer,9>,9>;

Integer det(Gram a) {
    Integer previous = 1;
    for (int k = 0; k < 8; ++k) {
        Integer pivot = a[k][k];
        if (pivot <= 0) throw std::runtime_error("nonpositive principal minor");
        for (int i = k+1; i < 9; ++i) {
            for (int j = i; j < 9; ++j) {
                a[i][j] = (pivot*a[i][j] - a[k][i]*a[k][j])/previous;
            }
        }
        previous = pivot;
    }
    if (a[8][8] <= 0) throw std::runtime_error("nonpositive determinant");
    return a[8][8];
}

Integer ninth(int n) {
    Integer v = 1;
    for (int i = 0; i < 9; ++i) v *= n;
    return v;
}

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    int cutoff = std::stoi(argv[2]);
    if (cutoff < 1 || cutoff > 10000) return 1;
    sqlite3* db = nullptr;
    if (sqlite3_open_v2(argv[1], &db, SQLITE_OPEN_READONLY, nullptr) != SQLITE_OK)
        throw std::runtime_error("cannot open SQLite database");
    sqlite3_stmt* query = nullptr;
    if (sqlite3_prepare_v2(db,"SELECT key,scale,gram FROM form",-1,&query,nullptr) != SQLITE_OK)
        throw std::runtime_error(sqlite3_errmsg(db));
    int rows = 0, hits = 0, large = 0, status;
    while ((status = sqlite3_step(query)) == SQLITE_ROW) {
        ++rows;
        if (sqlite3_column_bytes(query,2) != 90)
            throw std::runtime_error("unexpected matrix encoding");
        auto bytes = static_cast<const unsigned char*>(sqlite3_column_blob(query,2));
        Gram a{};
        int m = 32768, max_diag = 0, offset = 0;
        for (int i = 0; i < 9; ++i) {
            for (int j = i; j < 9; ++j) {
                int entry = static_cast<int>(bytes[offset])+256*static_cast<int>(bytes[offset+1]);
                if (entry >= 32768) entry -= 65536;
                offset += 2;
                a[i][j] = a[j][i] = entry;
            }
            m = std::min(m, static_cast<int>(a[i][i]));
            max_diag = std::max(max_diag, static_cast<int>(a[i][i]));
        }
        if (m <= 0) throw std::runtime_error("nonpositive diagonal");
        // For positive definite input the minors of order j have absolute
        // value at most max_diag^j (Gram and Hadamard inequalities). The
        // largest product difference uses two minors of order eight.
        // 2*200^16 < 2^127; all larger rows pass to arbitrary-precision Python.
        if (max_diag <= 200) {
            if (ninth(4)*det(a) >= cutoff*ninth(m)) continue;
        } else {
            ++large;
        }
        ++hits;
        std::cout << sqlite3_column_text(query,0) << '\t' << sqlite3_column_int(query,1);
        for (int i = 0; i < 9; ++i)
            for (int j = i; j < 9; ++j)
                std::cout << '\t' << static_cast<int>(a[i][j]);
        std::cout << '\n';
    }
    if (status != SQLITE_DONE) throw std::runtime_error(sqlite3_errmsg(db));
    sqlite3_finalize(query);
    sqlite3_close(db);
    std::cerr << "rows=" << rows << " hits=" << hits << " high-diagonal rows forwarded=" << large << '\n';
    if (rows != 4487813 || !std::cout.good()) return 1;
}
