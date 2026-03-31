// main.cpp
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <sstream>
#include <iomanip>
#include <algorithm>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <filesystem>
#include <array>

using namespace std;
namespace fs = std::filesystem;
using u8 = unsigned char;
const int W = 512, H = 512;

// utilities
inline int clampi(int x, int a=0, int b=255){ return x<a? a: (x>b? b: x); }
string fmt_double(double v){ ostringstream ss; ss<<fixed<<setprecision(2)<<v; return ss.str(); }
vector<string> split(const string &s, char sep){ vector<string> out; string cur; for(char c: s){ if(c==sep){ if(!cur.empty()){ out.push_back(cur); cur.clear(); } } else cur.push_back(c);} if(!cur.empty()) out.push_back(cur); return out; }

// IO
bool read_rgb_plane_file(const string &path, vector<u8> &R, vector<u8> &G, vector<u8> &B){
    ifstream f(path, ios::binary);
    if(!f) return false;
    R.assign(W*H,0); G.assign(W*H,0); B.assign(W*H,0);
    f.read((char*)R.data(), W*H);
    f.read((char*)G.data(), W*H);
    f.read((char*)B.data(), W*H);
    if(!f) return false;
    return true;
}
bool write_rgb_plane_file(const string &path, const vector<u8> &R, const vector<u8> &G, const vector<u8> &B){
    ofstream f(path, ios::binary);
    if(!f) return false;
    f.write((char*)R.data(), R.size());
    f.write((char*)G.data(), G.size());
    f.write((char*)B.data(), B.size());
    return true;
}
bool write_ppm(const string &path, int outW, int outH, const vector<u8> &R, const vector<u8> &G, const vector<u8> &B){
    ofstream f(path, ios::binary);
    if(!f) return false;
    f << "P6\n" << outW << " " << outH << "\n255\n";
    for(int y=0;y<outH;y++) for(int x=0;x<outW;x++){
        int idx = y*outW + x; char rgb[3] = { (char)R[idx], (char)G[idx], (char)B[idx] }; f.write(rgb,3);
    }
    return true;
}

// filtering (3x3 average)
void filtered_sample_3x3(const vector<u8> &chan, double xf, double yf, int &outval){
    int cx = (int)round(xf), cy = (int)round(yf);
    double sum = 0.0; int cnt = 0;
    for(int dy=-1; dy<=1; ++dy) for(int dx=-1; dx<=1; ++dx){
        int nx = cx+dx, ny = cy+dy;
        if(nx>=0 && nx<W && ny>=0 && ny<H){ sum += chan[ny*W + nx]; cnt++; }
    }
    if(cnt==0) outval = 0; else outval = (int)round(sum / cnt);
}

// quant helpers
vector<int> build_uniform_reps(int L){
    vector<int> reps(L);
    double interval = 256.0 / L;
    for(int i=0;i<L;i++){
        double center = interval*(i + 0.5);
        reps[i] = clampi((int)round(center));
    }
    return reps;
}
int quantize_with_reps_nearest(int value, const vector<int> &reps){
    int best = 0;
    int bestd = abs(value - reps[0]);
    for(int i=1;i<(int)reps.size();++i){
        int d = abs(value - reps[i]);
        if(d < bestd){ bestd = d; best = i; }
    }
    return reps[best];
}

// Lloyd-Max 1D
vector<int> lloyd_max_1d(const vector<u8> &channel, int L, int max_iters=100, double tol=1e-3){
    vector<double> c(L);
    for(int i=0;i<L;i++) c[i] = (255.0 * (i + 0.5) / L);
    vector<int> counts(L,0);
    vector<double> sums(L,0.0);
    for(int iter=0; iter<max_iters; ++iter){
        fill(counts.begin(), counts.end(), 0);
        fill(sums.begin(), sums.end(), 0.0);
        for(size_t i=0;i<channel.size();++i){
            int v = channel[i];
            int best = 0; double bestd = fabs(v - c[0]);
            for(int k=1;k<L;k++){
                double d = fabs(v - c[k]);
                if(d < bestd){ bestd = d; best = k; }
            }
            counts[best]++; sums[best] += v;
        }
        double maxmove = 0.0;
        for(int k=0;k<L;k++){
            double nc = (counts[k] > 0) ? (sums[k] / counts[k]) : c[k];
            maxmove = max(maxmove, fabs(nc - c[k]));
            c[k] = nc;
        }
        if(maxmove < tol) break;
    }
    vector<int> reps(L);
    for(int k=0;k<L;k++) reps[k] = clampi((int)round(c[k]));
    for(int k=0;k<L;k++) if(reps[k] < 0 || reps[k] > 255) reps[k] = clampi((int)round(255.0*(k+0.5)/L));
    return reps;
}

// histogram equal-mass reps from a channel vector
vector<int> build_hist_equal_reps(int L, const vector<u8> &channel){
    array<int,256> hist{}; hist.fill(0);
    for(auto v: channel) hist[v]++;
    array<int,256> cdf{}; cdf[0]=hist[0]; for(int i=1;i<256;i++) cdf[i]=cdf[i-1]+hist[i];
    int tot = cdf[255]; if(tot==0) return build_uniform_reps(L);
    double per = (double)tot / L;
    vector<int> reps(L,0);
    int cur = 0;
    for(int k=0;k<L;k++){
        double lo = k*per, hi = (k+1)*per;
        int a = cur; while(a<256 && cdf[a] <= (int)floor(lo)) ++a; if(a>=256) a=255;
        int b = a; while(b<256 && cdf[b] < (int)ceil(hi)) ++b; if(b>=256) b=255;
        long long s=0, c=0;
        for(int v=a; v<=b; ++v){ s += (long long)v * hist[v]; c += hist[v]; }
        if(c==0) reps[k] = clampi((a+b)/2); else reps[k] = clampi((int)round((double)s/c));
        cur = b+1; if(cur>=256) cur=255;
    }
    for(int i=1;i<L;i++) if(reps[i] <= reps[i-1]) reps[i] = clampi(reps[i-1]+1);
    return reps;
}

// small wrapper name compatibility
vector<int> build_log_reps_from_channel(int L, int /*M*/, const vector<u8> &channel_pixels){
    return build_hist_equal_reps(L, channel_pixels);
}

// compute totals vs original
pair<double,double> compute_errors_totals(const vector<u8> &Rorig, const vector<u8> &Gorig, const vector<u8> &Borig,
                                         const vector<u8> &qR, const vector<u8> &qG, const vector<u8> &qB)
{
    size_t N = min((size_t)Rorig.size(), qR.size());
    double mse=0, mae=0;
    for(size_t i=0;i<N;i++){
        double dr = (double)Rorig[i] - qR[i];
        double dg = (double)Gorig[i] - qG[i];
        double db = (double)Borig[i] - qB[i];
        mse += dr*dr + dg*dg + db*db;
        mae += fabs(dr)+fabs(dg)+fabs(db);
    }
    return {mse, mae};
}

// build resampled image (kept S==1 by default)
void build_resampled_copy(const vector<u8> &R,const vector<u8> &G,const vector<u8> &B,
                          vector<u8> &Rout, vector<u8> &Gout, vector<u8> &Bout, double S=1.0)
{
    int outW = max(1, (int)round(W*S));
    int outH = max(1, (int)round(H*S));
    Rout.assign(outW*outH,0); Gout.assign(outW*outH,0); Bout.assign(outW*outH,0);
    if(fabs(S-1.0) < 1e-9){
        for(int i=0;i<W*H;i++){ Rout[i]=R[i]; Gout[i]=G[i]; Bout[i]=B[i]; }
    } else {
        for(int y=0;y<outH;y++) for(int x=0;x<outW;x++){
            double sx = (double)x / S, sy = (double)y / S;
            int rv,gv,bv;
            filtered_sample_3x3(R,sx,sy,rv); filtered_sample_3x3(G,sx,sy,gv); filtered_sample_3x3(B,sx,sy,bv);
            int idx=y*outW+x; Rout[idx]=clampi(rv); Gout[idx]=clampi(gv); Bout[idx]=clampi(bv);
        }
    }
}

// forward declare process_single
struct RunResult { string out_rgb, out_ppm, csv; };
RunResult process_single(const string &infile, double S, int Q, int M, int E, bool writePPM=true);

// Compute errors without writing (used by standard analyze)
pair<double,double> compute_errors_only(const string &infile, double S, int Q, int M, int E){
    vector<u8> R, G, B;
    if(!read_rgb_plane_file(infile, R, G, B)){ cerr<<"Failed to read "<<infile<<"\n"; return { -1.0, -1.0 }; }
    vector<u8> Rout, Gout, Bout;
    build_resampled_copy(R,G,B, Rout,Gout,Bout, S);

    if(fabs(S - 1.0) < 1e-9 && Q == 24){
        return {0.0, 0.0};
    }

    int base_q = Q / 3;
    int rbits = base_q + (Q % 3 > 0 ? 1 : 0);
    int gbits = base_q + (Q % 3 > 1 ? 1 : 0);
    int bbits = base_q;
    int Lr = 1 << max(1, rbits);
    int Lg = 1 << max(1, gbits);
    int Lb = 1 << max(1, bbits);

    vector<int> repsR, repsG, repsB;
    if(M == -1){
        repsR = build_uniform_reps(Lr); repsG = build_uniform_reps(Lg); repsB = build_uniform_reps(Lb);
    } else if(M >= 0 && M <= 255){
        repsR = build_log_reps_from_channel(Lr, M, Rout);
        repsG = build_log_reps_from_channel(Lg, M, Gout);
        repsB = build_log_reps_from_channel(Lb, M, Bout);
    } else if(M == 256){
        repsR = lloyd_max_1d(Rout, Lr); repsG = lloyd_max_1d(Gout, Lg); repsB = lloyd_max_1d(Bout, Lb);
    } else {
        cerr<<"Unknown M\n"; return {-1,-1};
    }

    vector<u8> qR(Rout.size()), qG(Gout.size()), qB(Bout.size());
    for(size_t i=0;i<Rout.size();++i){
        qR[i] = (u8)quantize_with_reps_nearest(Rout[i], repsR);
        qG[i] = (u8)quantize_with_reps_nearest(Gout[i], repsG);
        qB[i] = (u8)quantize_with_reps_nearest(Bout[i], repsB);
    }

    return compute_errors_totals(R,G,B, qR,qG,qB);
}

// analyze folder and write combined CSV (multiples-of-3 Qs)
void analyze_folder(const string &folder){
    vector<int> Qs = {3,6,9,12,15,18,21,24};
    vector<int> Ms = {-1, 128, 256};
    string outcsv = "analysis_results.csv";
    ofstream out(outcsv);
    out << "image,Q,M,MSE_total,MAE_total\n";
    for(auto &p: fs::directory_iterator(folder)){
        if(!p.is_regular_file()) continue;
        if(p.path().extension() != ".rgb") continue;
        string path = p.path().string();
        string imageName = p.path().filename().string();
        cout << "Analyzing: " << imageName << "\n";
        for(int M: Ms){
            for(int Q: Qs){
                auto res = compute_errors_only(path, 1.0, Q, M, 0);
                double mse = res.first;
                double mae = res.second;
                cout << "  Q="<<Q<<" M="<<M<<" MSE="<<mse<<" MAE="<<mae<<"\n";
                out << imageName << "," << Q << "," << M << "," << fixed << setprecision(6) << mse << "," << mae << "\n";
            }
        }
    }
    out.close();
    cout << "Wrote " << outcsv << "\n";
}

// Generate comparison images for each .rgb in folder (uniform, log, optimal) at given Q
void generate_comparison_images(const string &folder, int Q){
    vector<int> Ms = {-1, 128, 256};
    for(auto &p: fs::directory_iterator(folder)){
        if(!p.is_regular_file()) continue;
        if(p.path().extension() != ".rgb") continue;

        string imagePath = p.path().string();
        string imageName = p.path().stem().string();

        cout << "Generating comparison images for: " << imageName << "\n";

        for(int M : Ms){
            process_single(imagePath, 1.0, Q, M, 0, true);

            string mode;
            if(M == -1) mode = "uniform";
            else if(M == 128) mode = "log";
            else mode = "optimal";

            string oldName = "out_1_00_" + to_string(Q) + "_" + to_string(M) + ".ppm";
            string newName = imageName + "_" + mode + "_Q" + to_string(Q) + ".ppm";

            try{
                if(fs::exists(oldName)){
                    if(fs::exists(newName)) fs::remove(newName);
                    fs::rename(oldName, newName);
                    cout << "  Wrote " << newName << "\n";
                } else {
                    cerr << "  Warning: expected " << oldName << " not found\n";
                }
            } catch(exception &e){
                cerr << "  Error renaming " << oldName << " -> " << newName << " : " << e.what() << "\n";
            }
        }
    }
    cout << "Done generating images.\n";
}

// Extra-credit folder runner: exhaustive splits, outputs CSV and images
void run_extra_credit_folder(const string &folder){
    vector<int> Ms = {-1, 128, 256};
    string csv = "extra_credit_analysis.csv";
    ofstream out(csv);
    out << "image,Q,M,mode,Rbits,Gbits,Bbits,MSE_total,MAE_total,ppm_path\n";
    fs::create_directory("out_images");

    for(auto &p: fs::directory_iterator(folder)){
        if(!p.is_regular_file()) continue;
        if(p.path().extension() != ".rgb") continue;
        string imgpath = p.path().string();
        string imgname = p.path().stem().string();
        cout << "Extra-credit processing: " << imgname << "\n";

        vector<u8> R,G,B;
        if(!read_rgb_plane_file(imgpath, R,G,B)){ cerr<<"  Failed to read "<<imgpath<<"\n"; continue; }
        vector<u8> Rout,Gout,Bout;
        build_resampled_copy(R,G,B, Rout,Gout,Bout, 1.0);

        for(int M: Ms){
            cout << "  Mode M="<<M<<"\n";
            for(int Q=1; Q<=24; ++Q){
                // equal-split
                int base_q = Q/3;
                int rbits = base_q + (Q%3>0?1:0);
                int gbits = base_q + (Q%3>1?1:0);
                int bbits = base_q;
                int Lr = 1<<max(1,rbits), Lg = 1<<max(1,gbits), Lb = 1<<max(1,bbits);

                vector<int> repsR, repsG, repsB;
                if(M == -1){
                    repsR = build_uniform_reps(Lr); repsG = build_uniform_reps(Lg); repsB = build_uniform_reps(Lb);
                } else if(M >= 0 && M <= 255){
                    repsR = build_hist_equal_reps(Lr, Rout);
                    repsG = build_hist_equal_reps(Lg, Gout);
                    repsB = build_hist_equal_reps(Lb, Bout);
                } else {
                    repsR = lloyd_max_1d(Rout, Lr);
                    repsG = lloyd_max_1d(Gout, Lg);
                    repsB = lloyd_max_1d(Bout, Lb);
                }
                vector<u8> qR = Rout, qG = Gout, qB = Bout;
                for(size_t i=0;i<qR.size();++i){
                    qR[i] = (u8)quantize_with_reps_nearest(qR[i], repsR);
                    qG[i] = (u8)quantize_with_reps_nearest(qG[i], repsG);
                    qB[i] = (u8)quantize_with_reps_nearest(qB[i], repsB);
                }
                auto errs_eq = compute_errors_totals(R,G,B, qR,qG,qB);
                string ppm_eq = "out_images/" + imgname + "_eq_Q" + to_string(Q) + "_M" + to_string(M) + ".ppm";
                write_ppm(ppm_eq, W, H, qR,qG,qB);
                out << imgname << "," << Q << "," << M << ",equal," << rbits << "," << gbits << "," << bbits << "," 
                    << fixed << setprecision(6) << errs_eq.first << "," << errs_eq.second << "," << ppm_eq << "\n";
                out.flush();

                // exhaustive search for best bit split (1..8 per channel, sum==Q)
                double bestMSE = numeric_limits<double>::infinity();
                double bestMAE = numeric_limits<double>::infinity();
                int best_rb=0,best_gb=0,best_bb=0;
                vector<u8> best_qR, best_qG, best_qB;
                for(int rb=1; rb<=8; ++rb){
                    for(int gb=1; gb<=8; ++gb){
                        int bb = Q - rb - gb;
                        if(bb < 1 || bb > 8) continue;
                        int Lr_c = 1<<rb, Lg_c = 1<<gb, Lb_c = 1<<bb;
                        vector<int> rreps, greps, breps;
                        if(M == -1){
                            rreps = build_uniform_reps(Lr_c); greps = build_uniform_reps(Lg_c); breps = build_uniform_reps(Lb_c);
                        } else if(M >= 0 && M <= 255){
                            rreps = build_hist_equal_reps(Lr_c, Rout);
                            greps = build_hist_equal_reps(Lg_c, Gout);
                            breps = build_hist_equal_reps(Lb_c, Bout);
                        } else {
                            rreps = lloyd_max_1d(Rout, Lr_c);
                            greps = lloyd_max_1d(Gout, Lg_c);
                            breps = lloyd_max_1d(Bout, Lb_c);
                        }
                        vector<u8> rc = Rout, gc = Gout, bc = Bout;
                        for(size_t i=0;i<rc.size();++i){
                            rc[i] = (u8)quantize_with_reps_nearest(rc[i], rreps);
                            gc[i] = (u8)quantize_with_reps_nearest(gc[i], greps);
                            bc[i] = (u8)quantize_with_reps_nearest(bc[i], breps);
                        }
                        auto errs = compute_errors_totals(R,G,B, rc,gc,bc);
                        if(errs.first < bestMSE){
                            bestMSE = errs.first; bestMAE = errs.second;
                            best_rb = rb; best_gb = gb; best_bb = bb;
                            best_qR = move(rc); best_qG = move(gc); best_qB = move(bc);
                        }
                    }
                }

                if(best_rb == 0){
                    out << imgname << "," << Q << "," << M << ",optimal,0,0,0,0,0,\n";
                } else {
                    string ppm_opt = "out_images/" + imgname + "_opt_Q" + to_string(Q) + "_M" + to_string(M) + ".ppm";
                    write_ppm(ppm_opt, W, H, best_qR, best_qG, best_qB);
                    out << imgname << "," << Q << "," << M << ",optimal," << best_rb << "," << best_gb << "," << best_bb << "," 
                        << fixed << setprecision(6) << bestMSE << "," << bestMAE << "," << ppm_opt << "\n";
                    out.flush();
                }
            } // Q
        } // M
    } // images
    out.close();
    cout << "Wrote aggregated CSV: " << csv << " and images in out_images/\n";
    cout << "You can now create your own plotting scripts to visualize the results.\n";
}

// process_single: supports E==1 extra-credit exhaustive split (per-image single-run)
RunResult process_single(const string &infile, double S, int Q, int M, int E, bool writePPM){
    vector<u8> R, G, B;
    if(!read_rgb_plane_file(infile, R, G, B)){ cerr<<"Failed to read "<<infile<<"\n"; exit(1); }
    int outW = max(1, (int)round(W * S));
    int outH = max(1, (int)round(H * S));
    vector<u8> Rout(outW*outH), Gout(outW*outH), Bout(outW*outH);
    build_resampled_copy(R,G,B, Rout,Gout,Bout, S);

    // If no quantization needed
    if(fabs(S - 1.0) < 1e-9 && Q == 24){
        string sval = fmt_double(S); for(char &c: sval) if(c=='.') c='_';
        string base = "out_" + sval + "_" + to_string(Q) + "_" + to_string(M);
        string rgbname = base + ".rgb"; string ppmname = base + ".ppm"; string csvname = string("errors_") + sval + "_" + to_string(Q) + "_" + to_string(M) + ".csv";
        if(!write_rgb_plane_file(rgbname, Rout, Gout, Bout)) cerr << "Warning: failed to write " << rgbname << "\n";
        if(writePPM){ if(!write_ppm(ppmname, outW, outH, Rout, Gout, Bout)) cerr << "Warning: failed to write " << ppmname << "\n"; }
        ofstream csv(csvname); csv << "MSE_total,MSE_per_pixel,MAE_total,MAE_per_pixel\n"; csv << "0,0,0,0\n"; csv.close();
        cout << "Wrote (no-quant): " << rgbname << " , " << ppmname << " , " << csvname << "\n";
        return { rgbname, ppmname, csvname };
    }

    // Equal-split baseline bits (used if E==0)
    int base_q = Q / 3;
    int rbits_eq = base_q + (Q % 3 > 0 ? 1 : 0);
    int gbits_eq = base_q + (Q % 3 > 1 ? 1 : 0);
    int bbits_eq = base_q;
    int Lr_eq = 1 << max(1, rbits_eq);
    int Lg_eq = 1 << max(1, gbits_eq);
    int Lb_eq = 1 << max(1, bbits_eq);

    // If E==1, perform exhaustive search for best split (rb,gb,bb) summing to Q,
    // where per-channel bits in [1..8]. Choose split minimizing MSE_total.
    vector<u8> chosenR = Rout, chosenG = Gout, chosenB = Bout;
    int chosen_rb = rbits_eq, chosen_gb = gbits_eq, chosen_bb = bbits_eq;
    string mode_used = "equal";
    double chosenMSE = numeric_limits<double>::infinity();
    double chosenMAE = numeric_limits<double>::infinity();

    if(E == 1){
        // brute-force all splits (rb,gb,bb >=1, <=8) with rb+gb+bb == Q
        for(int rb=1; rb<=8; ++rb){
            for(int gb=1; gb<=8; ++gb){
                int bb = Q - rb - gb;
                if(bb < 1 || bb > 8) continue;
                int Lr = 1<<rb, Lg = 1<<gb, Lb = 1<<bb;
                vector<int> repsR, repsG, repsB;
                if(M == -1){
                    repsR = build_uniform_reps(Lr); repsG = build_uniform_reps(Lg); repsB = build_uniform_reps(Lb);
                } else if(M >= 0 && M <= 255){
                    repsR = build_hist_equal_reps(Lr, Rout);
                    repsG = build_hist_equal_reps(Lg, Gout);
                    repsB = build_hist_equal_reps(Lb, Bout);
                } else {
                    repsR = lloyd_max_1d(Rout, Lr);
                    repsG = lloyd_max_1d(Gout, Lg);
                    repsB = lloyd_max_1d(Bout, Lb);
                }
                vector<u8> qR = Rout, qG = Gout, qB = Bout;
                for(size_t i=0;i<qR.size();++i){
                    qR[i] = (u8)quantize_with_reps_nearest(qR[i], repsR);
                    qG[i] = (u8)quantize_with_reps_nearest(qG[i], repsG);
                    qB[i] = (u8)quantize_with_reps_nearest(qB[i], repsB);
                }
                auto errs = compute_errors_totals(R,G,B, qR,qG,qB);
                if(errs.first < chosenMSE){
                    chosenMSE = errs.first; chosenMAE = errs.second;
                    chosen_rb = rb; chosen_gb = gb; chosen_bb = bb;
                    chosenR = move(qR); chosenG = move(qG); chosenB = move(qB);
                    mode_used = "optimal";
                }
            }
        }
        if(mode_used == "optimal"){
            cout << "  Extra-credit best split for " << infile << " Q="<<Q<<" M="<<M<<" => R="<<chosen_rb<<" G="<<chosen_gb<<" B="<<chosen_bb<<" MSE="<<chosenMSE<<"\n";
        } else {
            cout << "  Extra-credit: no valid split found for Q="<<Q<<", falling back to equal-split\n";
            mode_used = "equal";
        }
    }

    // If E != 1 or optimal not found, do equal-split baseline:
    if(mode_used == "equal"){
        vector<int> repsR = (M==-1? build_uniform_reps(Lr_eq) : (M>=0 && M<=255? build_hist_equal_reps(Lr_eq, Rout) : lloyd_max_1d(Rout, Lr_eq)));
        vector<int> repsG = (M==-1? build_uniform_reps(Lg_eq) : (M>=0 && M<=255? build_hist_equal_reps(Lg_eq, Gout) : lloyd_max_1d(Gout, Lg_eq)));
        vector<int> repsB = (M==-1? build_uniform_reps(Lb_eq) : (M>=0 && M<=255? build_hist_equal_reps(Lb_eq, Bout) : lloyd_max_1d(Bout, Lb_eq)));
        chosenR = Rout; chosenG = Gout; chosenB = Bout;
        for(size_t i=0;i<chosenR.size();++i){
            chosenR[i] = (u8)quantize_with_reps_nearest(chosenR[i], repsR);
            chosenG[i] = (u8)quantize_with_reps_nearest(chosenG[i], repsG);
            chosenB[i] = (u8)quantize_with_reps_nearest(chosenB[i], repsB);
        }
        auto errs = compute_errors_totals(R,G,B, chosenR,chosenG,chosenB);
        chosenMSE = errs.first; chosenMAE = errs.second;
        chosen_rb = rbits_eq; chosen_gb = gbits_eq; chosen_bb = bbits_eq;
    }

    // Write outputs
    string sval = fmt_double(S); for(char &c: sval) if(c=='.') c='_';
    string base = "out_" + sval + "_" + to_string(Q) + "_" + to_string(M);
    string rgbname = base + ".rgb"; string ppmname = base + ".ppm"; string csvname = string("errors_") + sval + "_" + to_string(Q) + "_" + to_string(M) + ".csv";
    if(!write_rgb_plane_file(rgbname, chosenR, chosenG, chosenB)) cerr << "Warning: failed to write " << rgbname << "\n";
    if(writePPM){ if(!write_ppm(ppmname, outW, outH, chosenR, chosenG, chosenB)) cerr << "Warning: failed to write " << ppmname << "\n"; }
    if(fabs(S - 1.0) < 1e-9){
        long long totalPixels = (long long)W * H;
        ofstream csv(csvname); csv << "mode,Rbits,Gbits,Bbits,MSE_total,MSE_per_pixel,MAE_total,MAE_per_pixel\n";
        csv << mode_used << "," << chosen_rb << "," << chosen_gb << "," << chosen_bb << ",";
        csv << fixed << setprecision(6) << chosenMSE << "," << (chosenMSE/totalPixels) << "," << chosenMAE << "," << (chosenMAE/totalPixels) << "\n";
        csv.close();
        cout << "Wrote: " << rgbname << " , " << ppmname << " , " << csvname << "\n";
    } else {
        cout << "Wrote: " << rgbname << " , " << ppmname << "\n"; cout << "Note: error CSV only written when S==1.0 (no resampling)\n";
    }
    return { rgbname, ppmname, csvname };
}

int main(int argc, char** argv){
    if(argc < 2){ cout << "Usage:\n  " << argv[0] << " <image.rgb> <S> <Q> <M> [E]\n  or: " << argv[0] << " --analyze <folder_with_rgb_files>\n  or: " << argv[0] << " --generate_images <folder_with_rgb_files> <Q>\n  or: " << argv[0] << " --extra <folder_with_rgb_files>\n"; return 0; }
    string a1 = argv[1];

    if(a1 == string("--generate_images")){
        if(argc < 4){ cerr << "Usage: --generate_images <folder_with_rgb_files> <Q>\n"; return 1; }
        string folder = argv[2];
        int Q = atoi(argv[3]);
        if(!fs::exists(folder)){ cerr<<"Folder not found: "<<folder<<"\n"; return 1; }
        generate_comparison_images(folder, Q);
        return 0;
    }

    if(a1 == string("--analyze")){
        if(argc < 3){ cerr << "Usage: --analyze <folder_with_rgb_files>\n"; return 1; }
        string folder = argv[2];
        if(!fs::exists(folder)){ cerr<<"Folder not found: "<<folder<<"\n"; return 1; }
        analyze_folder(folder);
        return 0;
    }

    if(a1 == string("--extra")){
        if(argc < 3){ cerr << "Usage: --extra <folder_with_rgb_files>\n"; return 1; }
        string folder = argv[2];
        if(!fs::exists(folder)){ cerr<<"Folder not found: "<<folder<<"\n"; return 1; }
        run_extra_credit_folder(folder);
        return 0;
    }

    if(a1 == string("--batch")){
        if(argc < 5){ cerr << "Batch usage: --batch <image.rgb> <S> \"3,6,9,...\" \"-1,128,256\" [E]\n"; return 1; }
        string infile = argv[2];
        double S = atof(argv[3]);
        vector<string> qstrs = split(argv[4], ','); vector<int> Qs; for(auto &s: qstrs) Qs.push_back(atoi(s.c_str()));
        vector<string> mstrs = split(argv[5], ','); vector<int> Ms; for(auto &s: mstrs) Ms.push_back(atoi(s.c_str()));
        int E = 0; if(argc >= 7) E = atoi(argv[6]);
        for(int Q: Qs) for(int M: Ms){ cout<<"=== Running Q="<<Q<<" M="<<M<<" E="<<E<<" ===\n"; process_single(infile, S, Q, M, E, true); }
        cout<<"Batch finished.\n";
        return 0;
    }

    // single-run
    if(argc < 5){ cerr << "Usage: <image.rgb> <S> <Q> <M> [E]\n"; return 1; }
    string infile = argv[1]; double S = atof(argv[2]); int Q = atoi(argv[3]); int M = atoi(argv[4]); int E = 0; if(argc>=6) E = atoi(argv[5]);
    if(S <= 0.0 || S > 1.0){ cerr << "S must be >0 and <=1\n"; return 1; }
    if(Q < 1 || Q > 24){ cerr << "Q must be 1..24\n"; return 1; }
    if(M < -1 || (M > 255 && M != 256)){ cerr << "M must be -1, 0..255 or 256\n"; return 1; }
    cout << "Processing: " << infile << " S=" << S << " Q=" << Q << " M=" << M << " E=" << E << "\n";
    process_single(infile, S, Q, M, E, true);
    return 0;
}
