#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Clock = chrono::steady_clock;

struct FastaRecord {
    string header;
    string sequence;
};

vector<FastaRecord> readFasta(const string& path) {
    ifstream in(path);
    if (!in) throw runtime_error("Could not open FASTA file: " + path);
    vector<FastaRecord> records;
    string line;
    FastaRecord current;
    bool haveRecord = false;
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (haveRecord) records.push_back(move(current));
            current = FastaRecord{};
            current.header = line.substr(1);
            haveRecord = true;
        } else {
            for (char c : line) {
                if (!isspace(static_cast<unsigned char>(c)))
                    current.sequence.push_back(static_cast<char>(toupper(static_cast<unsigned char>(c))));
            }
        }
    }
    if (haveRecord) records.push_back(move(current));
    return records;
}

string geneName(const string& header) {
    const string key = "[gene=";
    size_t p = header.find(key);
    if (p == string::npos) return header.substr(0, min<size_t>(header.size(), 45));
    p += key.size();
    size_t q = header.find(']', p);
    return header.substr(p, q == string::npos ? string::npos : q - p);
}

string reverseComplement(const string& s) {
    string result;
    result.reserve(s.size());
    for (auto it = s.rbegin(); it != s.rend(); ++it) {
        switch (*it) {
            case 'A': result.push_back('T'); break;
            case 'C': result.push_back('G'); break;
            case 'G': result.push_back('C'); break;
            case 'T': result.push_back('A'); break;
            default: result.push_back(*it); break;
        }
    }
    return result;
}

vector<int> referenceSearch(const string& text, const string& pattern) {
    vector<int> positions;
    size_t pos = 0;
    while ((pos = text.find(pattern, pos)) != string::npos) {
        positions.push_back(static_cast<int>(pos));
        ++pos; // Advance by one so overlapping matches are included.
    }
    return positions;
}

// ---------------- KMP ----------------
vector<int> kmpPrefix(const string& pattern) {
    vector<int> lps(pattern.size(), 0);
    int length = 0;
    for (size_t i = 1; i < pattern.size();) {
        if (pattern[i] == pattern[length]) lps[i++] = ++length;
        else if (length != 0) length = lps[length - 1];
        else lps[i++] = 0;
    }
    return lps;
}

vector<int> kmpSearch(const string& text, const string& pattern, const vector<int>& lps) {
    vector<int> positions;
    size_t i = 0, j = 0;
    while (i < text.size()) {
        if (text[i] == pattern[j]) { ++i; ++j; }
        if (j == pattern.size()) {
            positions.push_back(static_cast<int>(i - j));
            j = lps[j - 1];
        } else if (i < text.size() && text[i] != pattern[j]) {
            if (j != 0) j = lps[j - 1];
            else ++i;
        }
    }
    return positions;
}

// ---------------- Boyer-Moore (bad-character heuristic) ----------------
array<int, 256> bmLastOccurrence(const string& pattern) {
    array<int, 256> last;
    last.fill(-1);
    for (int i = 0; i < static_cast<int>(pattern.size()); ++i)
        last[static_cast<unsigned char>(pattern[i])] = i;
    return last;
}

vector<int> boyerMooreSearch(const string& text, const string& pattern,
                             const array<int, 256>& last) {
    vector<int> positions;
    const int n = static_cast<int>(text.size());
    const int m = static_cast<int>(pattern.size());
    int shift = 0;
    while (shift <= n - m) {
        int j = m - 1;
        while (j >= 0 && pattern[j] == text[shift + j]) --j;
        if (j < 0) {
            positions.push_back(shift);
            // Shift by one to retain overlapping matches.
            ++shift;
        } else {
            int bad = last[static_cast<unsigned char>(text[shift + j])];
            shift += max(1, j - bad);
        }
    }
    return positions;
}

// ---------------- Compressed suffix tree (Ukkonen's algorithm) ----------------
// DNA alphabet plus the unique terminal character '$'. Each node has five child slots.
class SuffixTree {
    struct Node {
        int child[5];
        int start;
        int end;       // -1 means a leaf whose end is the current global leafEnd.
        int link;
        Node(int s = -1, int e = -1, int root = 0) : start(s), end(e), link(root) {
            fill(child, child + 5, -1);
        }
    };

    string text;
    int originalLength;
    vector<Node> nodes;
    int root = 0;
    int activeNode = 0;
    int activeEdge = -1;
    int activeLength = 0;
    int remaining = 0;
    int leafEnd = -1;

    static int symbol(char c) {
        switch (c) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            case '$': return 4;
            default: throw runtime_error(string("Unexpected character in DNA sequence: ") + c);
        }
    }

    int edgeEnd(int node) const { return nodes[node].end == -1 ? leafEnd : nodes[node].end; }
    int edgeLength(int node) const { return edgeEnd(node) - nodes[node].start + 1; }

    int newNode(int start, int end) {
        nodes.emplace_back(start, end, root);
        return static_cast<int>(nodes.size()) - 1;
    }

    bool walkDown(int next) {
        int length = edgeLength(next);
        if (activeLength >= length) {
            activeEdge += length;
            activeLength -= length;
            activeNode = next;
            return true;
        }
        return false;
    }

    void extend(int pos) {
        leafEnd = pos;
        ++remaining;
        int lastCreatedInternal = -1;

        while (remaining > 0) {
            if (activeLength == 0) activeEdge = pos;
            int edgeSymbol = symbol(text[activeEdge]);
            int next = nodes[activeNode].child[edgeSymbol];

            if (next == -1) {
                int leaf = newNode(pos, -1);
                nodes[activeNode].child[edgeSymbol] = leaf;
                if (lastCreatedInternal != -1) {
                    nodes[lastCreatedInternal].link = activeNode;
                    lastCreatedInternal = -1;
                }
            } else {
                if (walkDown(next)) continue;
                if (text[nodes[next].start + activeLength] == text[pos]) {
                    if (lastCreatedInternal != -1 && activeNode != root) {
                        nodes[lastCreatedInternal].link = activeNode;
                        lastCreatedInternal = -1;
                    }
                    ++activeLength;
                    break;
                }

                int splitEnd = nodes[next].start + activeLength - 1;
                int split = newNode(nodes[next].start, splitEnd);
                nodes[activeNode].child[edgeSymbol] = split;
                int newLeaf = newNode(pos, -1);
                nodes[split].child[symbol(text[pos])] = newLeaf;
                nodes[next].start += activeLength;
                nodes[split].child[symbol(text[nodes[next].start])] = next;

                if (lastCreatedInternal != -1)
                    nodes[lastCreatedInternal].link = split;
                lastCreatedInternal = split;
            }

            --remaining;
            if (activeNode == root && activeLength > 0) {
                --activeLength;
                activeEdge = pos - remaining + 1;
            } else if (activeNode != root) {
                activeNode = nodes[activeNode].link;
            }
        }
    }

    void collectSubtree(int firstNode, int parentDepth, vector<int>& out) const {
        vector<pair<int, int>> stack;
        stack.emplace_back(firstNode, parentDepth);
        while (!stack.empty()) {
            auto [node, depthBeforeNode] = stack.back();
            stack.pop_back();
            bool leaf = true;
            for (int c = 0; c < 5; ++c) {
                int child = nodes[node].child[c];
                if (child != -1) {
                    leaf = false;
                    stack.emplace_back(child, depthBeforeNode + edgeLength(node));
                }
            }
            if (leaf) {
                // A leaf edge starts at suffixStart + the parent's string depth.
                int suffixStart = nodes[node].start - depthBeforeNode;
                if (suffixStart >= 0 && suffixStart < originalLength)
                    out.push_back(suffixStart);
            }
        }
    }

public:
    explicit SuffixTree(const string& genome) : text(genome + '$'), originalLength(static_cast<int>(genome.size())) {
        // At most about 2N nodes in a compact suffix tree. Reserving avoids costly reallocations.
        nodes.reserve(2 * text.size() + 5);
        nodes.emplace_back(-1, -1, 0);
        nodes[0].link = 0;
        for (int i = 0; i < static_cast<int>(text.size()); ++i) extend(i);
    }

    vector<int> search(const string& pattern) const {
        vector<int> positions;
        if (pattern.empty()) return positions;
        int node = root;
        int i = 0;
        int depthToNode = 0;
        while (i < static_cast<int>(pattern.size())) {
            int child = nodes[node].child[symbol(pattern[i])];
            if (child == -1) return positions;
            int length = edgeLength(child);
            int j = 0;
            while (j < length && i < static_cast<int>(pattern.size())) {
                if (text[nodes[child].start + j] != pattern[i]) return positions;
                ++j;
                ++i;
            }
            if (i == static_cast<int>(pattern.size())) {
                collectSubtree(child, depthToNode, positions);
                sort(positions.begin(), positions.end());
                return positions;
            }
            depthToNode += length;
            node = child;
        }
        return positions;
    }
};

template <typename Function>
double medianMilliseconds(Function function, int repetitions = 3) {
    vector<double> samples;
    for (int i = 0; i < repetitions; ++i) {
        auto start = Clock::now();
        function();
        auto finish = Clock::now();
        samples.push_back(chrono::duration<double, milli>(finish - start).count());
    }
    sort(samples.begin(), samples.end());
    return samples[samples.size() / 2];
}

struct Gene {
    string name;
    string sequence;
};

int main(int argc, char* argv[]) {
    try {
        if (argc != 3) {
            cerr << "Usage: " << argv[0] << " <genome.fna> <cds_genes.fna>\n";
            return 1;
        }

        cout << "Reading genome FASTA...\n";
        auto genomeRecords = readFasta(argv[1]);
        if (genomeRecords.empty()) throw runtime_error("No genome sequence found.");
        string genome = genomeRecords[0].sequence; // The genome FASTA contains one record.
        cout << "Genome length: " << genome.size() << " bases\n";

        cout << "Reading CDS FASTA...\n";
        auto allCds = readFasta(argv[2]);
        cout << "CDS records available: " << allCds.size() << "\n";
        if (allCds.empty()) throw runtime_error("No CDS sequences found.");

        // Sort CDS records by length and choose 20 evenly spaced lengths.
        // To choose genes manually later, replace this selection block with your preferred indices.
        vector<size_t> order(allCds.size());
        iota(order.begin(), order.end(), 0);
        sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return allCds[a].sequence.size() < allCds[b].sequence.size();
        });
        const size_t numberToSelect = min<size_t>(20, order.size());
        vector<Gene> genes;
        for (size_t i = 0; i < numberToSelect; ++i) {
            size_t rank = numberToSelect == 1 ? 0 : i * (order.size() - 1) / (numberToSelect - 1);
            const auto& record = allCds[order[rank]];
            genes.push_back({geneName(record.header), record.sequence});
        }

        cout << "\nSelected genes (spread across the CDS length range):\n";
        for (size_t i = 0; i < genes.size(); ++i)
            cout << "  " << i + 1 << ". " << genes[i].name << " (" << genes[i].sequence.size() << " bp)\n";

        cout << "\nBuilding suffix tree for the genome...\n";
        auto treeStart = Clock::now();
        SuffixTree tree(genome);
        auto treeFinish = Clock::now();
        double suffixBuildMs = chrono::duration<double, milli>(treeFinish - treeStart).count();
        cout << "Suffix tree construction: " << fixed << setprecision(3) << suffixBuildMs << " ms\n";

        ofstream csv("benchmark_results.csv");
        if (!csv) throw runtime_error("Could not create benchmark_results.csv");
        csv << "Gene,Length_bp,KMP_Preprocess_ms,KMP_Search_ms,BM_Preprocess_ms,BM_Search_ms,"
               "SuffixTree_Build_ms,SuffixTree_Search_ms,Total_Matches,Reverse_Matches\n";

        cout << "\nRunning correctness checks and benchmarks...\n";
        cout << left << setw(16) << "Gene" << right << setw(9) << "Length"
             << setw(14) << "KMP search" << setw(14) << "BM search"
             << setw(16) << "Tree search" << "  Status\n";

        for (const auto& gene : genes) {
            string forward = gene.sequence;
            string reverse = reverseComplement(forward);

            auto kmpPrepStart = Clock::now();
            auto kmpForwardLps = kmpPrefix(forward);
            auto kmpReverseLps = kmpPrefix(reverse);
            auto kmpPrepFinish = Clock::now();
            double kmpPrepMs = chrono::duration<double, milli>(kmpPrepFinish - kmpPrepStart).count();

            auto bmPrepStart = Clock::now();
            auto bmForwardLast = bmLastOccurrence(forward);
            auto bmReverseLast = bmLastOccurrence(reverse);
            auto bmPrepFinish = Clock::now();
            double bmPrepMs = chrono::duration<double, milli>(bmPrepFinish - bmPrepStart).count();

            vector<int> kmpF, kmpR, bmF, bmR, treeF, treeR;
            double kmpSearchMs = medianMilliseconds([&] {
                kmpF = kmpSearch(genome, forward, kmpForwardLps);
                kmpR = (reverse == forward) ? vector<int>{} : kmpSearch(genome, reverse, kmpReverseLps);
            });
            double bmSearchMs = medianMilliseconds([&] {
                bmF = boyerMooreSearch(genome, forward, bmForwardLast);
                bmR = (reverse == forward) ? vector<int>{} : boyerMooreSearch(genome, reverse, bmReverseLast);
            });
            double treeSearchMs = medianMilliseconds([&] {
                treeF = tree.search(forward);
                treeR = (reverse == forward) ? vector<int>{} : tree.search(reverse);
            });

            auto expectedF = referenceSearch(genome, forward);
            auto expectedR = (reverse == forward) ? vector<int>{} : referenceSearch(genome, reverse);
            bool correct = (kmpF == expectedF && kmpR == expectedR &&
                            bmF == expectedF && bmR == expectedR &&
                            treeF == expectedF && treeR == expectedR);
            if (!correct) {
                cerr << "\nERROR: Results disagree for gene " << gene.name << "\n";
                cerr << "Expected forward/reverse: " << expectedF.size() << "/" << expectedR.size() << "\n";
                cerr << "KMP: " << kmpF.size() << "/" << kmpR.size()
                     << ", BM: " << bmF.size() << "/" << bmR.size()
                     << ", suffix tree: " << treeF.size() << "/" << treeR.size() << "\n";
                return 2;
            }

            csv << '"' << gene.name << "\"," << gene.sequence.size() << ','
                << setprecision(6) << kmpPrepMs << ',' << kmpSearchMs << ','
                << bmPrepMs << ',' << bmSearchMs << ',' << suffixBuildMs << ','
                << treeSearchMs << ',' << (expectedF.size() + expectedR.size()) << ','
                << expectedR.size() << '\n';

            cout << left << setw(16) << gene.name.substr(0, 15) << right
                 << setw(9) << gene.sequence.size()
                 << setw(14) << fixed << setprecision(3) << kmpSearchMs
                 << setw(14) << bmSearchMs << setw(16) << treeSearchMs
                 << "  " << (correct ? "PASS" : "FAIL") << '\n';
        }

        cout << "\nAll algorithms returned the same matching positions.\n";
        cout << "Results saved to benchmark_results.csv\n";
        cout << "Note: genes are searched on both DNA strands (forward and reverse-complement).\n";
        cout << "Note: Boyer-Moore here uses the bad-character heuristic.\n";
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
