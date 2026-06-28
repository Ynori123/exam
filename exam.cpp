/*

final exam
中子屏蔽问题的蒙特卡罗模拟（两层介质）
选择介质：56,26 Fe; 207,82 Pb
平板屏蔽模型，每层介质宽度 a = 6cm, 12cm 可选
角度各向同性：Fe质心系， Pb实验室系
*/

#include "TRandom3.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TH1D.h"
#include "TMath.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TH1I.h"
#include "TH2D.h"
#include "TPad.h"
#include "TProfile.h"


#include <vector>
#include <iostream>
#include <iomanip>


#define SIM_NUM 1000000
#define PI 3.1415926


// table and 插值
#include <algorithm>
#include <fstream>
#include <regex>
#include <stdexcept>
#include <string>
#include <utility>
#include <cmath>
#include <limits>

struct XSTable {
    std::vector<double> E_eV;          // 能量，eV
    std::vector<double> sigma_barn;    // 微观截面，barn
    std::vector<double> logE;

    // 在 log(E) 上作线性插值；不允许静默外推
    double MicroBarn(double E) const {
        if (E_eV.empty()) {
            throw std::runtime_error("Cross-section table is empty.");
        }

        if (E < E_eV.front() || E > E_eV.back()) {
            throw std::out_of_range(
                "Energy is outside the cross-section table range."
            );
        }

        if (E == E_eV.front()) return sigma_barn.front();
        if (E == E_eV.back())  return sigma_barn.back();

        auto it = std::upper_bound(E_eV.begin(), E_eV.end(), E);
        std::size_t i = static_cast<std::size_t>(it - E_eV.begin()) - 1;

        double x = std::log(E);
        double t = (x - logE[i]) / (logE[i + 1] - logE[i]);

        return sigma_barn[i]
             + t * (sigma_barn[i + 1] - sigma_barn[i]);
    }
};

// 把 1.000000-5 变成 1.000000E-5，再交给 stod
double ParseNuclearNumber(std::string s) {
    for (char& c : s) {
        if (c == 'D' || c == 'd') c = 'E';
    }

    // 已经是标准科学记数法，如 1.0E+6
    if (s.find_first_of("Ee") == std::string::npos) {
        std::size_t expPos = s.find_first_of("+-", 1);

        if (expPos == std::string::npos) {
            throw std::runtime_error("Cannot parse nuclear number: " + s);
        }

        s.insert(expPos, "E");
    }

    return std::stod(s);
}

// 从一行中提取所有 1.000000-5 类型的数
std::vector<double> ExtractNuclearNumbers(const std::string& line) {
    static const std::regex numberPattern(
        R"([+-]?(?:(?:\d+\.\d*)|(?:\d*\.\d+)|\d+)(?:[EeDd][+-]?\d+|[+-]\d+))"
    );

    std::vector<double> values;

    for (std::sregex_iterator it(line.begin(), line.end(), numberPattern),
         end; it != end; ++it) {
        values.push_back(ParseNuclearNumber(it->str()));
    }

    return values;
}

XSTable ReadNuclearXSTable(const std::string& filename) {
    std::ifstream fin(filename);

    if (!fin) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    struct RawPoint {
        double E;
        double sigma;
        int lineNo;
    };

    std::vector<RawPoint> raw;
    std::string line;
    int lineNo = 0;

    while (std::getline(fin, line)) {
        ++lineNo;

        std::vector<double> x = ExtractNuclearNumbers(line);

        // 表头、横线、空行等
        if (x.empty()) continue;

        if (x.size() % 2 != 0) {
            throw std::runtime_error(
                "Odd number of numeric fields at line "
                + std::to_string(lineNo)
            );
        }

        // 每一行通常是 3 对 (E, sigma)，但这里允许任意对数
        for (std::size_t k = 0; k < x.size(); k += 2) {
            double E = x[k];
            double sigma = x[k + 1];

            if (!(E > 0.0) || !std::isfinite(E) || !std::isfinite(sigma)) {
                throw std::runtime_error(
                    "Invalid data at line " + std::to_string(lineNo)
                );
            }

            raw.push_back({E, sigma, lineNo});
        }
    }

    if (raw.empty()) {
        throw std::runtime_error("No numerical cross-section data found.");
    }

    std::stable_sort(raw.begin(), raw.end(),
                 [](const RawPoint& a, const RawPoint& b) {
                     return a.E < b.E;
                 });

    XSTable table;

    for (const auto& p : raw) {
        // 核反应积分截面不可为负
        // 网站中部分截面字段前的 '-' 是连接/渲染符号，
        // 对截面统一取正值；能量 p.E 不做任何修改。
        double sigma = std::abs(p.sigma);
        // 点值核数据库可用重复能量表示截面跳变。
        // stable_sort 保留原文件中相同能量点的顺序；这里保留后一个值，
        // 即把该能量点视为右极限值。
        if (!table.E_eV.empty()) {
            double Eprev = table.E_eV.back();
            double relDiff = std::abs(p.E - Eprev) / Eprev;

            if (relDiff < 1.0e-12) {
                double sigmaOld = table.sigma_barn.back();

                double scale = std::max({
                    1.0,
                    std::abs(sigmaOld),
                    std::abs(sigma)
                });

                if (std::abs(sigma - sigmaOld) > 1.0e-10 * scale) {
                    std::cerr << "XS jump: E = " << p.E
                            << " eV, old = " << sigmaOld
                            << " barn, new = " << sigma
                            << " barn; keep new value."
                            << std::endl;
                }

                // 相同能量时，保留文件中后出现的值
                table.sigma_barn.back() = sigma;
                continue;
            }
        }

        table.E_eV.push_back(p.E);
        table.sigma_barn.push_back(sigma);
        table.logE.push_back(std::log(p.E));
    }

    return table;
}

// 材料
constexpr double BARN_TO_CM2 = 1.0e-24;
constexpr double AVOGADRO = 6.02214076e23;

double AtomDensity(double rho_g_cm3, double molarMass_g_mol) {
    return rho_g_cm3 * AVOGADRO / molarMass_g_mol;
}

struct MaterialXS {
    XSTable total;
    XSTable elastic;
    double atomDensity_cm3;

    double SigmaTotal(double E_eV) const {
        return atomDensity_cm3
             * total.MicroBarn(E_eV)
             * BARN_TO_CM2;
    }

    double SigmaElastic(double E_eV) const {
        return atomDensity_cm3
             * elastic.MicroBarn(E_eV)
             * BARN_TO_CM2;
    }
};

void GetMacroXS(const MaterialXS& mat, double E_eV,
                double& sigma_t, double& sigma_el)
{
    sigma_t  = mat.SigmaTotal(E_eV);
    sigma_el = mat.SigmaElastic(E_eV);

    if (!std::isfinite(sigma_t) || !std::isfinite(sigma_el) ||
        sigma_t <= 0.0 || sigma_el < 0.0 || sigma_el > sigma_t)
    {
        throw std::runtime_error(
            "Invalid cross sections: Sigma_t=" + std::to_string(sigma_t)
            + ", Sigma_el=" + std::to_string(sigma_el)
        );
    }
}

// -------------------------------------------------------------
double EscapePro(double z, double mu, double E_eV, double a, const MaterialXS& Fe, const MaterialXS& Pb){
    if(mu <= 0.0) return 0.0;
    if(z < 0.0 || z >= 2.0 * a) return 0.0;
    double tau = 0.0;

    if(z < a){
        // in Fe
        tau += Fe.SigmaTotal(E_eV) * (a - z) / mu;
        tau += Pb.SigmaTotal(E_eV) * a /mu;
    }else{
        // in Pb
        tau += Pb.SigmaTotal(E_eV) * (2.0 * a - z) / mu;
    }

    return TMath::Exp(-tau);
}

struct FlightResult{
    double z;
    int m_id;
    double sigma_t;
    double sigma_el;
    int status; // 0 碰撞，-1 左侧出界， +1右侧出界
};

FlightResult SampleFlight(double z, double mu, double E_eV, double a, const MaterialXS& Fe, const MaterialXS& Pb, TRandom3& r){
    double tau = - TMath::Log(r.Uniform(0.0, 1.0));
    const double eps = 1.0e-12;

    while(1){
        if(z <= 0 && mu < 0){
            return {0, 1, 0, 0, -1};
        }
        if(z >= 2.0 * a && mu > 0){
            return {2.0 * a, 2, 0, 0, +1};
        }

        int mat_id;
        if(z < a || std::abs(z - a) < eps && mu < 0){
            mat_id = 1;
        }else{
            mat_id = 2;
        }

        double s_t, s_el;

        if(mat_id == 1){
            s_t = Fe.SigmaTotal(E_eV);
            s_el = Fe.SigmaElastic(E_eV);
        }else{
            s_t = Pb.SigmaTotal(E_eV);
            s_el = Pb.SigmaElastic(E_eV);
        }

        // 几乎横向运动，概率很小
        if(std::abs(mu) < 1.0e-14){
            return {z, mat_id, s_t, s_el, 0};
        }

        // 当前方向上最近的几何边界
        double z_b;
        if(mu > 0){
            z_b = (z < a ? a : 2.0 * a);
        }else{
            z_b = (z > a ? a : 0.0);
        }
 
        double s_to_b = (z_b - z) / mu;
        if(s_to_b < 0){
            s_to_b = 0;
        }

        double tau_to_b = s_t * s_to_b;

        // 层内碰撞
        if(tau < tau_to_b){
            double s_c = tau / s_t;
            double z_c = z + s_c * mu;
            return {z_c, mat_id, s_t, s_el, 0};
        }
        // 层外，先穿过该层
        tau -= tau_to_b;
        z = z_b;
        if(z <= eps){
            return {0, mat_id, s_t, s_el, -1};
        }
        if(z >= 2.0 * a - eps){
            return {2.0 * a, mat_id, s_t, s_el, +1};
        }
        // z == a，继续进入下一层
    }

}



// main

void exam(){
    
    // 1. Init
    // 能量
    std::vector<double> Energy = {1.0, 2.0, 3.0, 5.0, 10.0, 15.0};  // MeV
    // 反应截面   cm^-1
    XSTable feTotal, feElastic, pbTotal, pbElastic;

    try {
        feTotal   = ReadNuclearXSTable("Fe_total.txt");
        feElastic = ReadNuclearXSTable("Fe_el.txt");

        pbTotal   = ReadNuclearXSTable("Pb_total.txt");
        pbElastic = ReadNuclearXSTable("Pb_el.txt");
    }
    catch (const std::exception& e) {
        std::cerr << "Cross-section file error: "
                  << e.what() << std::endl;
        return;
    }

    MaterialXS Fe {
        feTotal,
        feElastic,
        AtomDensity(7.874, 55.845)
    };

    MaterialXS Pb {
        pbTotal,
        pbElastic,
        AtomDensity(11.34, 207.2)
    };

    double a = 6.0; // 厚度 cm
    int A_Fe = 56, A_Pb = 207; // 原子量
    // data for output
    int direct_count = 0; // 穿出
    double S_P = 0.0; // 中子对穿透的贡献
    double W_m = 1.0; // 权重
    double P_1 = 0.0; // direct
    double P_2 = 0.0; // SE
    std::vector<double> P_direct;
    std::vector<double> Sigma_direct;
    std::vector<double> P_SE;
    std::vector<double> Sigma_SE;
    // 中子信息
    double z = 0.0;
    double energy = 0.0;
    double cos_a = 1.0;
    int m_id = 0; // 当前介质索引, Fe: 1, Pb: 2;
    double c_sig_t = 1.0; // 当前介质的总宏观截面
    double c_sig_el = 1.0; // 当前介质弹性散射宏观截面
    // 只考虑吸收和弹性散射
    double p_0 = 0.0; // 发生弹性散射的概率
    bool is_stop = false;
    double ep0 = 1e-6; // 权重截断
    // for drawing pictures
    std::vector<double> n_W_m; // 记录权重
    std::vector<double> n_energy_D; // 记录穿出中子末态能量分布
    std::vector<double> n_energy_SE;
    std::vector<double> n_angle_D; // 角度分布
    std::vector<double> n_angle_SE;
    std::vector<int> n_scatter_D;
    std::vector<int> n_scatter_SE;
    int plotIndex = 4;
    int MAX_SCAT = 20;

    TRandom3 r(0);

    // 假设初始按照一定角度入射
    cos_a = r.Uniform(0, 1);


    for(int i = 0; i < Energy.size(); i++){

        double sum1 = 0.0;
        double sum2 = 0.0;
        direct_count = 0;
        int scatter_count = 0;

        // Direct simulations
        for(int j = 0; j < SIM_NUM; j++){
            // reset
            energy = Energy[i] * 1.0e6;   // eV
            z = 0.0;
            // 假设初始按照一定角度入射
            cos_a = r.Uniform(0, 1);
            is_stop = false;
            scatter_count = 0;

            while(!is_stop){
                // 输运抽样
                FlightResult flight = SampleFlight(z, cos_a, energy, a, Fe, Pb, r);

                z = flight.z;
                m_id = flight.m_id;
                c_sig_t = flight.sigma_t;
                c_sig_el = flight.sigma_el;

                if(flight.status == -1){
                    is_stop = true; 
                    break;
                }
                if(flight.status == +1){
                    direct_count += 1;
                    sum1 += 1;
                    sum2 += 1; // 1 * 1
                    is_stop = true;
                    if(i == plotIndex){
                        double e_out = energy / Energy[i] / 1.0e6;
                        n_energy_D.push_back(e_out);
                        n_angle_D.push_back(cos_a);
                        n_scatter_D.push_back(scatter_count);
                    }

                    break;
                }
                // 能量抽样
                double r2 = r.Uniform(0, 1);
                double r3 = r.Uniform(-1, 1);
                double r4 = 2.0 * PI * r.Uniform(0 ,1);
                p_0 = c_sig_el / c_sig_t;
                if(r2 <= p_0){
                    // 发生弹性散射
                    double A = 0;
                    double mu_c = 0.0; // 质心系散射角余弦
                    double mu_L = 0.0; // 实验室系散射角余弦
                    double cos_chi = cos(r4);
                    if(m_id == 1){ // Fe
                        mu_c = r3;
                        A = static_cast<double>(A_Fe);
                        double r_bar = (A - 1) / (A + 1) * (A - 1) / (A + 1);
                        energy = energy / 2 * (1 + r_bar + (1 - r_bar) * mu_c);
                        mu_L = (1 + A * mu_c) / sqrt(1 + A * A + 2 * A * mu_c);
                        double sin_theta_L = sqrt(1 - mu_L * mu_L);
                        cos_a = cos_a * mu_L + sqrt(1 - cos_a * cos_a) * sin_theta_L * cos_chi;  
                    }else{ // Pb
                        A = static_cast<double>(A_Pb);
                        mu_L = r3;
                        double tmp = (mu_L + sqrt(A * A - 1 + mu_L * mu_L));
                        energy = energy / (A + 1) / (A + 1) * tmp * tmp;
                        double sin_theta_L = sqrt(1 - mu_L * mu_L);
                        cos_a = cos_a * mu_L + sqrt(1 - cos_a * cos_a) * sin_theta_L * cos_chi;                 
                    }
                    // record scatter times(Only E = 10 MeV)
                    if(i == plotIndex){
                        scatter_count += 1;
                    }
                }else{
                    // 被吸收
                    is_stop = true;
                    break;
                }
            }
        }
        P_1 = sum1 / SIM_NUM;

        double mean_x2 = sum2 / SIM_NUM;
        double sigmaP1 = std::sqrt(std::max(0.0, (mean_x2 - P_1 * P_1) / (SIM_NUM - 1)));

        P_direct.push_back(P_1);
        Sigma_direct.push_back(sigmaP1);



        sum1 = 0.0;
        sum2 = 0.0;
        S_P = 0.0;
        scatter_count = 0;
        // 统计估计法 SE
        for(int j = 0; j < SIM_NUM; j++){
            // reset
            energy = Energy[i] * 1.0e6;   // eV
            z = 0.0;
            // 假设初始按照一定角度入射
            cos_a = r.Uniform(0, 1);
            is_stop = false;
            W_m = 1.0;
            scatter_count = 0;
            double historyScore = 0.0;
            
            while(!is_stop){ 
                // in S_m
                double p_escape = EscapePro(z, cos_a, energy, a, Fe, Pb);
                double score = W_m * p_escape;
                if(score > 0.0){
                    historyScore += score;
                    if(i == plotIndex){
                        n_W_m.push_back(score);
                        n_energy_SE.push_back(energy / Energy[i] / 1.0e6);
                        n_angle_SE.push_back(cos_a);
                        n_scatter_SE.push_back(scatter_count);
                    }     
                }

                // 输运抽样
                FlightResult flight = SampleFlight(z, cos_a, energy, a, Fe, Pb, r);

                z = flight.z;
                m_id = flight.m_id;
                c_sig_t = flight.sigma_t;
                c_sig_el  = flight.sigma_el;

                if(flight.status == -1) {
                    is_stop = true;
                    break;
                }
                if(flight.status == +1) {
                    is_stop = true;
                    break;
                }
                // 未出界，可以计算尚存因子
                W_m = W_m * c_sig_el / c_sig_t;
                // 人为截断
                if(W_m < ep0){
                    is_stop = true;
                    break;
                }
                scatter_count += 1;

                // 能量抽样
                // double r2 = r.Uniform(0, 1);
                double r3 = r.Uniform(-1, 1);
                double r4 = 2.0 * PI * r.Uniform(0, 1);
                // 发生弹性散射
                double A = 0;
                double mu_c = 0.0; // 质心系散射角余弦
                double mu_L = 0.0; // 实验室系散射角余弦
                double cos_chi = cos(r4);
                if(m_id == 1){ // Fe
                    mu_c = r3;
                    A = static_cast<double>(A_Fe);
                    double r_bar = (A - 1) / (A + 1) * (A - 1) / (A + 1);
                    energy = energy / 2 * (1 + r_bar + (1 - r_bar) * mu_c);
                    mu_L = (1 + A * mu_c) / sqrt(1 + A * A + 2 * A * mu_c);
                    double sin_theta_L = sqrt(1 - mu_L * mu_L);
                    cos_a = cos_a * mu_L + sqrt(1 - cos_a * cos_a) * sin_theta_L * cos_chi;
                }else{ // Pb
                    A = static_cast<double>(A_Pb);
                    mu_L = r3;
                    double tmp = (mu_L + sqrt(A * A - 1 + mu_L * mu_L));
                    energy = energy / (A + 1) / (A + 1) * tmp * tmp;
                    double sin_theta_L = sqrt(1 - mu_L * mu_L);
                    cos_a = cos_a * mu_L + sqrt(1 - cos_a * cos_a) * sin_theta_L * cos_chi;                
                }
            }
            sum1 += historyScore;
            sum2 += historyScore * historyScore;
        }
        P_2 = sum1 / SIM_NUM;
        mean_x2 = sum2 / SIM_NUM;
        double sigmaP2 = std::sqrt(std::max(0.0, (mean_x2 - P_2 * P_2) / (SIM_NUM - 1)));

        P_SE.push_back(P_2);
        Sigma_SE.push_back(sigmaP2);
    }

    // cout
    std::cout << SIM_NUM << "times simulations" << std::endl;
    std::cout << " Method        Energy(MeV)    Possibility    Sigma" << std::endl;
    std::cout << "-------------------------------------------------------------" << std::endl;
    for(int i = 0; i < Energy.size(); i++){
        std::cout << " Direct       " 
                  << std::setw(8)  << Energy[i]     << "      "
                  << std::setw(10) << P_direct[i]   << "  "
                  << std::setw(10) << Sigma_direct[i] << std::endl;
    }
    std::cout << "-------------------------------------------------------------" << std::endl;
    for(int i = 0; i < Energy.size(); i++){
        std::cout << " SE           " 
                  << std::setw(8)  << Energy[i]     << "      "
                  << std::setw(10) << P_SE[i]       << "  "
                  << std::setw(10) << Sigma_SE[i]    << std::endl;
    }

    // pictures
    // Engery vs Possibility
    TCanvas* c1 = new TCanvas("c1", "c1", 800, 600);
    int nE = Energy.size();
    std::vector<double> ex(nE, 0.0);
    TGraphErrors* gDirect = new TGraphErrors(nE, Energy.data(), P_direct.data(), ex.data(), Sigma_direct.data());
    TGraphErrors* gSE = new TGraphErrors(nE, Energy.data(), P_SE.data(), ex.data(), Sigma_SE.data());
    gDirect->SetTitle("Transmission probability; Inital energy E_{0} (MeV);P_{trans}");
    gDirect->SetMarkerStyle(20);
    gDirect->SetMarkerColor(kBlue + 1);
    gDirect->SetLineColor(kBlue + 1);

    gSE->SetMarkerStyle(21);
    gSE->SetMarkerColor(kRed + 1);
    gSE->SetLineColor(kRed + 1);

    gDirect->Draw("APL");
    gSE->Draw("PL SAME");

    TLegend* leg = new TLegend(0.62, 0.72, 0.87, 0.87);
    leg->AddEntry(gDirect, "Direct Monte Carlo", "lp");
    leg->AddEntry(gSE, "Staistical estmation", "lp");

    c1->SaveAs("transmission.pdf");

    // histogram: Engery of escaping neutron (10MeV)
    TCanvas* c2 = new TCanvas("c2", "c2", 800, 600);
    TH1D* hE_D = new TH1D("hE_D", "Escaping neutron energy spectrum;E_{out}/E_{0};Probability density", 60, 0.0, 1.0);
    TH1D* hE_SE = new TH1D("hE_SE", "Escaping neutron energy spectrum;E_{out}/E_{0};Probability density", 60, 0.0, 1.0);
    hE_D->Sumw2();
    hE_SE->Sumw2();
    for(int i = 0; i < n_energy_D.size(); i++){
        hE_D->Fill(n_energy_D[i]);
    }
    for(int i = 0; i < n_energy_SE.size(); i++){
        hE_SE->Fill(n_energy_SE[i], n_W_m[i]);
        // hE_SE->Fill(n_energy_SE[i]);
    }
    gStyle->SetOptStat(0);

    hE_D->Scale(1.0 / SIM_NUM, "width");
    hE_SE->Scale(1.0 / SIM_NUM, "width");
    hE_D->SetLineColor(kBlue + 1);
    hE_SE->SetLineColor(kRed + 1);
    hE_D->Draw("HIST");
    hE_SE->Draw("HIST SAME");

    TLegend* legE = new TLegend(0.62, 0.72, 0.87, 0.87);
    legE->AddEntry(hE_D, "Direct", "l");
    legE->AddEntry(hE_SE, "SE", "l");
    legE->Draw();

    c2->SaveAs("eacaping_energy_spectrum.pdf");

    // histogram: Angle of escaping neutron (10MeV)
    TCanvas* c3 = new TCanvas("c3", "c3", 800, 600);
    TH1D* hA_D = new TH1D("hA_D", "Angular distribution of escaping neutrons;u = cos#theta;Probability density", 50, 0.0, 1.0);
    TH1D* hA_SE = new TH1D("hA_SE", "Angular distribution of escaping neutrons;u = cos#theta;Probability density", 50, 0.0, 1.0);
    hA_D->Sumw2();
    hA_SE->Sumw2();
    for(int i = 0; i < n_angle_D.size(); i++){
        hA_D->Fill(n_angle_D[i]);
    }
    for(int i= 0; i < n_angle_SE.size(); i++){
        hA_SE->Fill(n_angle_SE[i], n_W_m[i]);
    }
    gStyle->SetOptStat(0);
    
    hA_D->Scale(1.0 / SIM_NUM, "width");
    hA_SE->Scale(1.0 / SIM_NUM, "width");
    hA_D->SetLineColor(kBlue + 1);
    hA_SE->SetLineColor(kRed + 1);
    hA_D->Draw("HIST");
    hA_SE->Draw("HIST SAME");
    
    TLegend* legMu = new TLegend(0.62, 0.72, 0.87, 0.87);
    legMu->AddEntry(hA_D, "Direct", "l");
    legMu->AddEntry(hA_SE, "SE", "l");
    legMu->Draw();

    c3->SaveAs("escaping_angular_distribution.pdf");

    // scatter times
    TCanvas* c4 = new TCanvas("c4", "c4", 800, 600);
    TH1D* hS_D = new TH1D("hS_D", "Scattering number of escaping neutrons;Number of elastic scatterings;Transmission contribution", 15, -0.5, 14.5);
    TH1D* hS_SE = new TH1D("hS_SE", "Scattering number of escaping neutrons;Number of elastic scatterings;Transmission contribution", 15, -0.5, 14.5);
    hS_D->Sumw2();
    hS_SE->Sumw2();
    for(int i = 0; i < n_scatter_D.size(); i++){
        hS_D->Fill(n_scatter_D[i]);
    }
    for(int i = 0; i < n_scatter_SE.size(); i++){
        hS_SE->Fill(n_scatter_SE[i], n_W_m[i]);
        // hE_SE->Fill(n_scatter_SE[i]);
    }
    gStyle->SetOptStat(0);
    
    hS_D->Scale(1.0 / SIM_NUM, "width");
    hS_SE->Scale(1.0 / SIM_NUM, "width");
    hS_D->SetLineColor(kBlue + 1);
    hS_SE->SetLineColor(kRed + 1);
    hS_D->Draw("HIST");
    hS_SE->Draw("HIST SAME");

    TLegend* legS = new TLegend(0.62, 0.72, 0.87, 0.87);
    legS->AddEntry(hS_D, "Direct", "l");
    legS->AddEntry(hS_SE, "SE", "l");
    legS->Draw();

    c4->SaveAs("scatter_number_distribution.pdf");

    // 2D Histogram Energy vs Scatter Numbers
    TCanvas* c5 = new TCanvas("c5", "c5", 1600, 500);
    TH2D* h2D_D = new TH2D("h2D_D", "Escaping neutrons: energy vs scattering number (Direct);E_{out}/E_{0};Number of elastic scatterings", 25, 0.0, 1.0, MAX_SCAT + 1, -0.5, MAX_SCAT + 0.5);
    TH2D* h2D_SE = new TH2D("h2D_SE", "Escaping neutrons: energy vs scattering number (SE);E_{out}/E_{0};Number of elastic scatterings", 25, 0.0, 1.0, MAX_SCAT + 1, -0.5, MAX_SCAT + 0.5);
    h2D_D->Sumw2();
    h2D_SE->Sumw2();
    for(int i = 0; i < n_energy_D.size(); i++){
        h2D_D->Fill(n_energy_D[i], n_scatter_D[i]);
    }
    for(int i = 0; i < n_energy_SE.size(); i++){
        h2D_SE->Fill(n_energy_SE[i], n_scatter_SE[i], n_W_m[i]);
    }
    h2D_D->Scale(1.0 / SIM_NUM);
    h2D_SE->Scale(1.0 / SIM_NUM);
    h2D_D->GetZaxis()->SetTitle("Transmission probability / bin");
    h2D_SE->GetZaxis()->SetTitle("Transmission probability / bin");

    gStyle->SetOptStat(0);
    c5->Divide(2, 1);
    double zMax = std::max(h2D_D->GetMaximum(), h2D_SE->GetMaximum());
    h2D_D->SetMaximum(zMax);
    h2D_SE->SetMaximum(zMax);
    c5->cd(1);
    gPad->SetRightMargin(0.14);
    h2D_D->Draw("CLOZ");
    c5->cd(2);
    gPad->SetRightMargin(0.14);
    h2D_SE->Draw("CLOZ");

    c5->SaveAs("ScatterVsEnergy.pdf");


    return;
}