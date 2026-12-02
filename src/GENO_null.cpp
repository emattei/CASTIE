#define ARMA_USE_SUPERLU 1
//[[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
//[[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <omp.h>
#include <string>
#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <ctime>// include this header for calculating execution time
#include <cassert>
#include <boost/date_time.hpp> // for gettimeofday and timeval
#include "GENO_null.hpp"


using namespace Rcpp;
using namespace std;
using namespace RcppParallel;

namespace null_geno {

/*
NullGenoClass::NullGenoClass(std::string bedfile, std::string bimfile, std::string famfile, std::vector<int> & subSampleInGeno, std::vector<bool> & indicatorGenoSamplesWithPheno, float memoryChunk, bool  isDiagofKinSetAsOne)
{
	
	setGenoObj(bedfile, bimfile, famfile, subSampleInGeno, indicatorGenoSamplesWithPheno, memoryChunk, isDiagofKinSetAsOne);

}
*/


NullGenoClass::NullGenoClass(){
	
}	


void NullGenoClass::set_std_geno_look_up_arr(float t_maf_val, float t_invsd_val, arma::fvec & t_std_geno_look_up_arr){
                float maf_val2 = 2*t_maf_val;
                t_std_geno_look_up_arr(0) = (0-maf_val2)*t_invsd_val;
                t_std_geno_look_up_arr(1) = (1-maf_val2)*t_invsd_val;
                t_std_geno_look_up_arr(2) = (2-maf_val2)*t_invsd_val;
}



void NullGenoClass::set_sparse_kin_look_up_arr(float t_maf_val, float t_invsd_val){
                float maf_val2 = 2*t_maf_val;
                float a0 = (0-maf_val2)*t_invsd_val;
                float a1 = (1-maf_val2)*t_invsd_val;
                float a2 = (2-maf_val2)*t_invsd_val;

                m_s_kin_look_up_arr[0][0] = a0*a0;
                m_s_kin_look_up_arr[0][1] = a0*a1;
                m_s_kin_look_up_arr[0][2] = a0*a2;
                m_s_kin_look_up_arr[1][0] = m_s_kin_look_up_arr[0][1];
                m_s_kin_look_up_arr[1][1] = a1*a1;
                m_s_kin_look_up_arr[1][2] = a1*a2;
                m_s_kin_look_up_arr[2][0] = m_s_kin_look_up_arr[0][2];
                m_s_kin_look_up_arr[2][1] = m_s_kin_look_up_arr[1][2];
                m_s_kin_look_up_arr[2][2] = a2*a2;

}

void NullGenoClass::set_genotype(unsigned char* t_c, const int t_pos, const int t_geno) {
                (*t_c) |= (t_geno << (t_pos << 1));
}


void NullGenoClass::init_one_snp_geno(){
                m_size_of_esi = (m_nnomissing+3)/4;
                int k = 8;
                while (k > 0){
                        -- k;
                        m_bits_val[k] = 1 << k;
                }
}

arma::ivec* NullGenoClass::get_one_snp_geno(size_t t_snp_idx){
               m_one_snp_geno.zeros(m_nnomissing);

                //avoid large continuous memory usage
                int index_of_vector_pointer = t_snp_idx/m_num_markers_of_each_array;
                int snp_idx_in_vec = t_snp_idx % m_num_markers_of_each_array;
                ////////////////

                size_t start_idx = m_size_of_esi * snp_idx_in_vec;
                size_t ind= 0;
                unsigned char geno1;
                int buffer_geno;
                for(size_t i=start_idx; i< start_idx+m_size_of_esi - 1; i++){
                        //geno1 = genoVec[i];
                        geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i); //avoid large continuous memory usage
                        for(int j=0; j<4; j++){
                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                buffer_geno = 2-(a+b);
                                m_one_snp_geno[ind] = buffer_geno;
                                ind++;
                                geno1 = geno1 >> 1;
                                //if(ind >= Nnomissing){

                                ////printf("%d, %d-%d-%d-%f-%d\n",Start_idx, genoVec[i] ,a ,b , m_OneSNP_Geno[ind-1] , m_size_of_esi);
                                //        return & m_OneSNP_Geno;
                                //}
                        }
                }

                size_t i = start_idx+m_size_of_esi - 1;
                geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i);
                for(int j=0; j<4; j++){
                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                buffer_geno = 2-(a+b);
                                m_one_snp_geno[ind] = buffer_geno;
                                ind++;
                                geno1 = geno1 >> 1;
                                if(ind >= m_nnomissing){

                                ////printf("%d, %d-%d-%d-%f-%d\n",Start_idx, genoVec[i] ,a ,b , m_OneSNP_Geno[ind-1] , m_size_of_esi);
                                        return & m_one_snp_geno;
                                }
                }

                return & m_one_snp_geno;
 }



arma::ivec* NullGenoClass::get_one_snp_geno_for_var_ratio(size_t t_snp_idx){
                m_one_snp_geno.zeros(m_nnomissing);
                //avoid large continuous memory usage
                int index_of_vector_pointer = t_snp_idx/m_num_markers_of_each_array;
                int snp_idx_in_vec = t_snp_idx % m_num_markers_of_each_array;
                ////////////////

                size_t start_idx = m_size_of_esi * snp_idx_in_vec;
                size_t ind= 0;
                unsigned char geno1;
                int buffer_geno;
                for(size_t i=start_idx; i< start_idx+m_size_of_esi-1; i++){
                        //geno1 = genoVec[i];
                        geno1 = m_geno_vec_of_pointers_for_var_ratio[index_of_vector_pointer]->at(i); //avoid large continuous memory usage
                        for(int j=0; j<4; j++){
                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                buffer_geno = 2-(a+b);
                                m_one_snp_geno[ind] = buffer_geno;
                                ind++;
                                geno1 = geno1 >> 1;
                                //if(ind >= Nnomissing){

                                //printf("%d, %d-%d-%d-%f-%d\n",Start_idx, genoVec[i] ,a ,b , m_OneSNP_Geno[ind-1] , m_size_of_esi);
                                //        return & m_OneSNP_Geno;
                                //}
                        }
                }

                size_t i = start_idx+m_size_of_esi-1;
                geno1 = m_geno_vec_of_pointers_for_var_ratio[index_of_vector_pointer]->at(i); //avoid large continuous memory usage
                for(int j=0; j<4; j++){
                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                buffer_geno = 2-(a+b);
                                m_one_snp_geno[ind] = buffer_geno;
                                ind++;
                                geno1 = geno1 >> 1;
                                if(ind >= m_nnomissing){

                                //printf("%d, %d-%d-%d-%f-%d\n",Start_idx, genoVec[i] ,a ,b , m_OneSNP_Geno[ind-1] , m_size_of_esi);
                                        return & m_one_snp_geno;
                                }
                  }



                return & m_one_snp_geno;
}



void NullGenoClass::get_one_snp_geno_at_beginning(size_t t_snp_idx, vector<int> & t_index_na, vector<unsigned char> & t_geno_vec_one_marker_old, float & t_alt_freq, float & t_missing_rate, int & t_mac,  int & t_allele_count, bool & t_pass_qc, size_t t_snp_idx_new, bool & t_pass_var_ratio , size_t t_snp_idx_vr){
	                arma::ivec m_one_snp_geno_temp;
                m_one_snp_geno_temp.zeros(m_n);
                m_one_snp_geno.zeros(m_nnomissing);
                int m_size_of_esi_temp = (m_n+3)/4;
                size_t ind= 0;
                unsigned char geno1;
                int buffer_geno;
                int u;
                t_allele_count = 0;
                int num_missing = 0;
                for(int i=0; i< (m_size_of_esi_temp - 1); i++){
                        geno1 = t_geno_vec_one_marker_old[i];
                        for(int j=0; j<4; j++){
                                u = j & 3;

                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                if (b == 1 && a == 0){
                                        buffer_geno = 3;
                                }else if(b == 0 && a == 0){
                                        buffer_geno = 2;
                                }else if(b == 0 && a == 1){
                                        buffer_geno = 1;
                                }else if(b == 1 && a == 1){
                                        buffer_geno = 0;
                                }else{
                                        cout << "Error GENO!!\n";
                                        break;
                                }


                                //getGenotype(&geno1, u, bufferGeno);
                                //printf("%d", geno1);
        //                      std::cout << "bufferGeno " << bufferGeno << std::endl;
                                /*
                                switch(geno1){
                                 case HOM_REF: break;
                                 case HET: sum+=1; break;
                                 case HOM_ALT: sum+=2; break;
                                 case MISSING: numMissing++; break;
                                }
                                */
                                m_one_snp_geno_temp[ind] = buffer_geno;
                                //if(SNPIdx == 0){
                                //      std::cout << "[ind] " << ind << std::endl;
                                //      std::cout << "indicatorGenoSamplesWithPheno_in[ind] " << indicatorGenoSamplesWithPheno_in[ind] << std::endl;
                                //}
                                if(m_indicator_geno_samples_with_pheno_in[ind]){
                                        if(buffer_geno == 3){
        //                                      std::cout << "SNPIdx " << SNPIdx << std::endl;
        //                                      std::cout << "ind " << ind << std::endl;
                                                num_missing++;
                                                //indexNA.push_back(ptrsubSampleInGeno[ind])
                                        }else{
                                                t_allele_count = t_allele_count + buffer_geno;
                                        }
                                }
                                ind++;
                                geno1 = geno1 >> 1;
                          }

              }
		                int i = m_size_of_esi_temp - 1;
                geno1 = t_geno_vec_one_marker_old[i];
                //std::cout << "N " << N << std::endl;
                //while(ind < N){
                        for(int j=0; j<4; j++){
                                u = j & 3;

                                int b = geno1 & 1 ;
                                geno1 = geno1 >> 1;
                                int a = geno1 & 1 ;
                                if (b == 1 && a == 0){
                                        buffer_geno = 3;
                                }else if(b == 0 && a == 0){
                                        buffer_geno = 2;
                                }else if(b == 0 && a == 1){
                                        buffer_geno = 1;
                                }else if(b == 1 && a == 1){
                                        buffer_geno = 0;
                                }else{
                                        cout << "Error GENO!!\n";
                                        break;
                                }

                                m_one_snp_geno_temp[ind] = buffer_geno;
                                //if(SNPIdx == 0){
                                //        std::cout << "[ind] " << ind << std::endl;
                                //        std::cout << "indicatorGenoSamplesWithPheno_in[ind] " << indicatorGenoSamplesWithPheno_in[ind] << std::endl;
                                //}
                                if(m_indicator_geno_samples_with_pheno_in[ind]){
                                        if(buffer_geno == 3){
        //                                      std::cout << "SNPIdx " << SNPIdx << std::endl;
        //                                      std::cout << "ind " << ind << std::endl;
                                                num_missing++;
                                        }else{
                                                t_allele_count = t_allele_count + buffer_geno;
                                        }
                                }
                                ind++;
                                geno1 = geno1 >> 1;
                                if(ind == (m_n)){
                                break;
                                }
                          }
                //}


              t_alt_freq = t_allele_count/float((m_nnomissing-num_missing) * 2);
              //sum = 0;
              //std::cout << "missingRate " << missingRate << std::endl;
              //std::cout << "maxMissingRate " << maxMissingRate << std::endl;
              t_missing_rate = num_missing/float(m_nnomissing);

              //int indxInOut = 0;
              //if(minMAFtoConstructGRM > 0){
              //if(altFreq >= minMAFtoConstructGRM && altFreq <= (1-minMAFtoConstructGRM) && missingRate <= maxMissingRate){
                int fillin_missing_geno = int(round(2*t_alt_freq));

                if(num_missing > 0){
                       //for(int indx=0; indx < Nnomissing; indx++){
                                                //cout << "HERE5\n";
                        //      u = indx & 3;
                        //      bufferGeno = m_OneSNP_GenoTemp[ptrsubSampleInGeno[indx] - 1];
                        t_allele_count = t_allele_count + fillin_missing_geno*num_missing;

                        //              if(bufferGeno == 3){
                        //                      bufferGeno = fillinMissingGeno;
                        //                      alleleCount = alleleCount + bufferGeno;
                        //              }
                        //      }
                        /*
                                //setGenotype(&geno2, u, bufferGeno);
                                if(bufferGeno == 0){
                                        setGenotype(&geno2, u, HOM_ALT);
                                }else if(bufferGeno == 1){
                                        setGenotype(&geno2, u, HET);
                                }else if(bufferGeno == 2){
                                        setGenotype(&geno2, u, HOM_REF);
                                }
                                //else{
                                //        setGenotype(&geno1, u, MISSING);
                                        //m_OneSNP_Geno[j] = 0;  //12-18-2017
                                //}

                                if(u == 3 || indx == (Nnomissing-1)){
                                        genoVecofPointers[SNPIdx/numMarkersofEachArray]->push_back(geno2); //avoid large continuous memory usage
                                        geno2 = 0;
                                }
                */
                }

		             t_alt_freq = t_allele_count/float(m_nnomissing * 2);

             unsigned char geno2 = 0;
             t_pass_qc = false;
             t_pass_var_ratio = false;
             float maf = std::min(t_alt_freq, 1-t_alt_freq);
             t_mac = std::min(t_allele_count, int(m_nnomissing) * 2 - t_allele_count);


                if(maf >= m_min_maf_to_construct_grm && t_missing_rate <= m_max_missing_rate){
                        t_pass_qc = true;
                }
                if(m_is_var_ratio){
                        if(m_max_mac_var_ratio != -1){ //if estimating categorical variance ratios
                           if(t_mac >= m_min_mac_var_ratio && t_mac < m_max_mac_var_ratio){
                                t_pass_var_ratio = true;
                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr].reset(new vector<unsigned char>);
                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr]->reserve(m_num_markers_of_each_array*ceil(float(m_nnomissing)/4));
                           }else if(t_mac >= m_max_mac_var_ratio){
                                   //randomly select 200 markers for estimating the variance ratio for the last MAC category
                                   //if(numberofMarkers_varRatio_common < 200){
                                        //if(static_cast<int>(SNPIdx) == 123){
                                        //      std::cout << "123" << std::endl;
                                        //      bool isIng_randMarkerIndforVR = arma::any(g_randMarkerIndforVR == static_cast<int>(SNPIdx));
                                        //      std::cout << "isIng_randMarkerIndforVR " << isIng_randMarkerIndforVR << std::endl;
                                        //}
                                        t_pass_var_ratio = arma::any(m_rand_marker_ind_for_vr == static_cast<int>(t_snp_idx));
                                        if(t_pass_var_ratio){
                                                //std::cout << "SNPIdx " << SNPIdx << std::endl;
                                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr].reset(new vector<unsigned char>);
                                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr]->reserve(m_num_markers_of_each_array*ceil(float(m_nnomissing)/4));
                                                m_number_of_markers_var_ratio_common = m_number_of_markers_var_ratio_common + 1;
                                                //passVarRatio = false;
                                        }
                                  //}
                        //      passVarRatio = true;
                        }
                        }else{
                                if(t_mac >= m_min_mac_var_ratio){
                                   //randomly select 200 markers for estimating the variance ratio for the last MAC category
                                   //if(numberofMarkers_varRatio_common < 200){
                                        //if(static_cast<int>(SNPIdx) == 123){
                                        //      std::cout << "123" << std::endl;
                                        //      bool isIng_randMarkerIndforVR = arma::any(g_randMarkerIndforVR == static_cast<int>(SNPIdx));
                                        //      std::cout << "isIng_randMarkerIndforVR " << isIng_randMarkerIndforVR << std::endl;
                                        //}
                                        t_pass_var_ratio = arma::any(m_rand_marker_ind_for_vr == static_cast<int>(t_snp_idx));
                                        if(t_pass_var_ratio){
                                                //std::cout << "SNPIdx " << SNPIdx << std::endl;
                                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr].reset(new vector<unsigned char>);
                                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr]->reserve(m_num_markers_of_each_array*ceil(float(m_nnomissing)/4));
                                                m_number_of_markers_var_ratio_common = m_number_of_markers_var_ratio_common + 1;
                                                //passVarRatio = false;
                                        }
                                  //}
                        //      passVarRatio = true;
                        }


                        }
                        //avoid the overlap between markers for GRM and markers for variance ratio estimation
                        if(t_pass_var_ratio){
                                t_pass_qc = false;
                        }
                      //}
                }

                if(t_pass_qc | t_pass_var_ratio){
                        for(int indx=0; indx < m_nnomissing; indx++){
                                                //cout << "HERE5\n";
                              u = indx & 3;
                              buffer_geno = m_one_snp_geno_temp[m_ptr_sub_sample_in_geno[indx] - 1];
                              if(buffer_geno == 3){
                                buffer_geno = fillin_missing_geno;
                              }
                              if(buffer_geno == 0){
                                        set_genotype(&geno2, u, HOM_ALT);
                                }else if(buffer_geno == 1){
                                        set_genotype(&geno2, u, HET);
                                }else if(buffer_geno == 2){
                                        set_genotype(&geno2, u, HOM_REF);
                              }
                              if(u == 3 || indx == (m_nnomissing-1)){
                                       if(t_pass_var_ratio){
                                                m_geno_vec_of_pointers_for_var_ratio[t_snp_idx_vr/m_num_markers_of_each_array]->push_back(geno2); //avoid large continuous memory usage
                                        }
                                        if(t_pass_qc){
						                                                m_geno_vec_of_pointers[t_snp_idx_new/m_num_markers_of_each_array]->push_back(geno2);
                                        }
                                        geno2 = 0;
                              }
                        }
                }
            // altFreq = alleleCount/float(Nnomissing * 2);

}

int NullGenoClass::get_one_snp_std_geno(size_t t_snp_idx, arma::fvec * t_out ){
                //avoid large continuous memory usage
                int index_of_vector_pointer = t_snp_idx/m_num_markers_of_each_array;
                int snp_idx_in_vec = t_snp_idx % m_num_markers_of_each_array;
                ////////////////
                //std::cout << "indexOfVectorPointer " << indexOfVectorPointer << std::endl;
                t_out->zeros(m_nnomissing);
                //std::cout << "m_size_of_esi " << m_size_of_esi << std::endl;
                //std::cout << "SNPIdxinVec " << SNPIdxinVec << std::endl;
                //std::cout << "genoVecofPointers[indexOfVectorPointer]->size() " << genoVecofPointers[indexOfVectorPointer]->size() << std::endl;



                size_t start_idx = m_size_of_esi * snp_idx_in_vec;

                //std::cout << "Start_idx " << Start_idx << std::endl;
                size_t ind= 0;
                unsigned char geno1;

                float freq = m_allele_freq_vec[t_snp_idx];
                //cout << "Get_OneSNP_StdGeno here" << endl;
                float inv_std = m_invstdv_vec[t_snp_idx];

                arma::fvec std_geno_look_up_arr(3);
                set_std_geno_look_up_arr(freq, inv_std, std_geno_look_up_arr);
//              std::cout << "freq " << freq << endl;
//              std::cout << "invStd " << invStd << endl;

                //setStdGenoLookUpArr(freq, invStd);
                //std::cout << "stdGenoLookUpArr[0]: " << stdGenoLookUpArr[0] << std::endl;
                //std::cout << "stdGenoLookUpArr[1]: " << stdGenoLookUpArr[1] << std::endl;
                //std::cout << "stdGenoLookUpArr[2]: " << stdGenoLookUpArr[2] << std::endl;
//              cout << "Get_OneSNP_StdGeno here2"  << endl;
                for(size_t i=start_idx; i< start_idx+m_size_of_esi-1; i++){
//                      geno1 = genoVec[i];
                        geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i);

                        for(int j=0; j<4; j++){
                        int b = geno1 & 1 ;
                        geno1 = geno1 >> 1;
                        int a = geno1 & 1 ;
                        //(*out)[ind] = ((2-(a+b)) - 2*freq)* invStd;;
                        (*t_out)[ind] = std_geno_look_up_arr(2-(a+b));
//                      std::cout << "a " << a << endl;
//                      std::cout << "b " << b << endl;
//                      std::cout << "(*out)[ind] " << (*out)[ind] << endl;
                        ind++;
                        geno1 = geno1 >> 1;

//                      if(ind >= Nnomissing){
//                              cout << "Get_OneSNP_StdGeno " << SNPIdx << endl;
//                              cout << "Nnomissing " << Nnomissing << endl;
//                              stdGenoLookUpArr.clear();
//                              return 1;
//                      }
                        }
                }


                size_t i = start_idx+m_size_of_esi-1;
                geno1 = m_geno_vec_of_pointers[index_of_vector_pointer]->at(i);

                for(int j=0; j<4; j++){
                        int b = geno1 & 1 ;
                        geno1 = geno1 >> 1;
                        int a = geno1 & 1 ;
                        (*t_out)[ind] = std_geno_look_up_arr(2-(a+b));
                        ind++;
                        geno1 = geno1 >> 1;

                        if(ind >= m_nnomissing){
                                std_geno_look_up_arr.clear();
                                return 1;
                        }
                }
                //cout << "SNPIdx " << SNPIdx << endl;

                std_geno_look_up_arr.clear();
                return 1;
}


arma::fvec* NullGenoClass::get_diag_of_std_geno(){

                arma::fvec * temp = &m_one_snp_std_geno;
                // Not yet calculated
                //cout << "size(m_DiagStd)[0] " << size(m_DiagStd)[0] << endl;
                if(size(m_diag_std)[0] != m_nnomissing){
                        m_diag_std.zeros(m_nnomissing);
                        for(size_t i=0; i< m_number_of_markers_with_maf_ge_min_maf_to_construct_grm; i++){
                                //if(alleleFreqVec[i] >= minMAFtoConstructGRM && alleleFreqVec[i] <= 1-minMAFtoConstructGRM){


                                get_one_snp_std_geno(i, temp);

                                /*if(i == 0){
                                        cout << "setgeno mark7 " << i <<  endl;
                                        for(int j=0; j<10; ++j)
                                        {
                                                cout << (*temp)[j] << ' ';
                                        }
                                        cout << endl;
                                }
                                */
                                m_diag_std = m_diag_std + (*temp) % (*temp);

                                //}
                //              std::cout << "i " << i << std::endl;
                //              std::cout << "numberofMarkerswithMAFge_minMAFtoConstructGRM " << numberofMarkerswithMAFge_minMAFtoConstructGRM << std::endl;
                        }

                }
/*
                std::cout << "test\n";
                for(int i=0; i<10; ++i)
                {
                  cout << m_DiagStd[i] << ' ';
                }
                cout << endl;
*/
                return & m_diag_std;
}


arma::fvec* NullGenoClass::get_diag_of_std_geno_loco(){
                //if(size(m_DiagStd_LOCO)[0] != Nnomissing){
                //m_DiagStd_LOCO.zeros(Nnomissing);
                  //      for(size_t i=startIndex; i<= endIndex; i++){
                                //if(i < startIndex || i > endIndex){
                //                      if(alleleFreqVec[i] >= minMAFtoConstructGRM && alleleFreqVec[i] <= 1-minMAFtoConstructGRM){
                  //                            Get_OneSNP_StdGeno(i, temp);
                    //                          m_DiagStd_LOCO = m_DiagStd_LOCO + (*temp) % (*temp);
                //                              Msub_MAFge_minMAFtoConstructGRM = Msub_MAFge_minMAFtoConstructGRM + 1;
                //                      }
                                //}
                 //       }


                //m_DiagStd_LOCO = m_DiagStd - geno.mtx_DiagStd_LOCO.col(geno.chromIndex);
                m_diag_std_loco = m_mtx_diag_std_loco.col(m_chrom_index);
                m_msub_maf_ge_min_maf_to_construct_grm_single_chr  = m_msub_maf_ge_min_maf_to_construct_grm_by_chr(m_chrom_index);
                //}

                return & m_diag_std_loco;
}


void NullGenoClass::set_geno_obj(std::string t_bedfile, std::string t_bimfile, std::string t_famfile, std::vector<int> & t_sub_sample_in_geno, std::vector<bool> & t_indicator_geno_samples_with_pheno, float t_memory_chunk, bool  t_is_diag_of_kin_set_as_one){

               //cout << "OK1\n";
                m_set_kin_diag_to_one = t_is_diag_of_kin_set_as_one;
                m_ptr_sub_sample_in_geno = t_sub_sample_in_geno;
                m_indicator_geno_samples_with_pheno_in = t_indicator_geno_samples_with_pheno;
                m_nnomissing = t_sub_sample_in_geno.size();
                // reset
                //genoVec.clear();
                m_allele_freq_vec.clear();
                m_mac_vec.clear();
                m_invstdv_vec.clear();
                // a second load on the same object starts afresh: the loop below appends to these and counts on
                free_geno_buffers();
                m_diag_std.reset();
                m_invstdv_vec0.clear();
                m_allele_freq_vec0.clear();
                m_mac_vec0.clear();
                m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec.clear();
                m_number_of_markers_with_maf_ge_min_maf_to_construct_grm = 0;
                m_invstdv_vec0_for_var_ratio.clear();
                m_allele_freq_vec0_for_var_ratio.clear();
                m_mac_vec0_for_var_ratio.clear();
                m_marker_index_vec0_for_var_ratio.clear();
                m_number_of_markers_var_ratio = 0;
                m_number_of_markers_var_ratio_common = 0;

                m_m=0;
                m_n=0;

                //std::string bedfile = genofile+".bed";
                //std::string bimfile = genofile+".bim";
                //std::string famfile = genofile+".fam";
                std::string junk;
                //cout << "OK2\n";
                //count the number of individuals
                ifstream test_famfile;
                test_famfile.open(t_famfile.c_str());
                if (!test_famfile.is_open()){
                        printf("Error! fam file not open!");
                        return ;
                }
                int index_row = 0;
                while (std::getline(test_famfile,junk)){
                        index_row = index_row + 1;
                        junk.clear();
                }
                m_n = index_row;
                test_famfile.clear();
                //cout << "OK3\n";
                //count the number of markers
                ifstream test_bimfile;
                test_bimfile.open(t_bimfile.c_str());
                if (!test_bimfile.is_open()){
                        printf("Error! bim file not open!");
                        return ;
                }
                index_row = 0;
                while (std::getline(test_bimfile,junk)){
                        index_row = index_row + 1;
                        junk.clear();
                }
                m_m = index_row;
                test_bimfile.clear();

                junk.clear();
                //cout << "OK3b\n";
                // Init OneSNP Geno
                init_one_snp_geno();
                //cout << "OK3c\n";

                //std::string junk;
                index_row = 0;
                int buffer;
                int total_read=0;

                std::vector<unsigned char> geno_vec_one_marker_old;
                std::vector<unsigned char> geno_vec_one_marker_new;
                /////////////////////////////
                // Added for reserve for genoVec
                size_t nbyte_old = ceil(float(m_n)/4);
                size_t nbyte_new = ceil(float(m_nnomissing)/4);
                size_t reserve = ceil(float(m_nnomissing)/4) * m_m + m_m*2;
                cout << "nbyte: " << nbyte_old << endl;
                cout << "nbyte: " << nbyte_new << endl;
                cout << "reserve: " << reserve << endl;

                geno_vec_one_marker_old.reserve(nbyte_old);
                geno_vec_one_marker_old.resize(nbyte_old);
                //genoVec.reserve(reserve);

                //cout << "OK4\n";

                ifstream test_bedfile;
                test_bedfile.open(t_bedfile.c_str(), ios::binary);
                if (!test_bedfile.is_open()){
                        printf("Error! file open!");
                        return;
                }
                //printf("\nM: %zu, N: %zu, Reserve: %zu\n", M, N, reserveTemp);
                printf("\nM: %zu, N: %zu\n", m_m, m_n);
		                //test_bedfile.seekg(3);
                //set up the array of vectors for genotype
                //numMarkersofEachArray = floor((memoryChunk*pow (10.0, 9.0))/(ceil(float(N)/4)));
                //cout << "numMarkersofEachArray: " << numMarkersofEachArray << endl;
                m_num_markers_of_each_array = 1;
                //if(M % numMarkersofEachArray == 0){
                        //numofGenoArray = M / numMarkersofEachArray;
                        m_num_of_geno_array = m_m;
                        m_geno_vec_of_pointers.resize(m_num_of_geno_array);
                        m_geno_vec_of_pointers_for_var_ratio.resize(m_num_of_geno_array);
                        //cout << "size of genoVecofPointers: " << genoVecofPointers.size() << endl;
                        for (int i = 0; i < m_num_of_geno_array ; i++){
                                m_geno_vec_of_pointers[i].reset(new vector<unsigned char>);
                                m_geno_vec_of_pointers[i]->reserve(m_num_markers_of_each_array*ceil(float(m_nnomissing)/4));
                        }

                //}
                /*else{
                        numofGenoArray = M/numMarkersofEachArray + 1;
                        genoVecofPointers.resize(numofGenoArray);
                        numMarkersofLastArray = M - (numofGenoArray-1)*numMarkersofEachArray;
                        cout << "size of genoVecofPointers: " << genoVecofPointers.size() << endl;
                        try{
                        for (int i = 0; i < numofGenoArray-1; i++){
                                genoVecofPointers[i] = new vector<unsigned char>;
                                genoVecofPointers[i]->reserve(numMarkersofEachArray*ceil(float(Nnomissing)/4));
                        }
                        genoVecofPointers[numofGenoArray-1] = new vector<unsigned char>;
                        genoVecofPointers[numofGenoArray-1]->reserve(numMarkersofLastArray*ceil(float(Nnomissing)/4));
                        }
                        catch(std::bad_alloc& ba)
                        {
                                std::cerr << "bad_alloc caught1: " << ba.what() << '\n';
                                exit(EXIT_FAILURE);
                        }
                }*/

                cout << "setgeno mark1" << endl;
                arma::ivec g_rand_marker_ind_for_vr_temp;
                //randomly select common markers for variance ratio
                if(m_is_var_ratio){
                         g_rand_marker_ind_for_vr_temp = arma::randi(1000, arma::distr_param(0,m_m-1));
                         m_rand_marker_ind_for_vr = arma::unique(g_rand_marker_ind_for_vr_temp);
                         //arma::ivec g_randMarkerIndforVR_sort = arma::sort(g_randMarkerIndforVR);
                         //g_randMarkerIndforVR_sort.print("g_randMarkerIndforVR_sort");
                }
                //alleleFreqVec.zeros(M);
                //invstdvVec.zeros(M);
                //MACVec.zeros(M);
                float freq, Std, inv_std, missing_rate;
                int allele_count, mac;
                std::vector<int> index_na;
                int length_index_na;
                int index_geno;
                int index_bit;
                int fillin_missing_geno;
                int b2;
                int a2;

                size_t ind= 0;
                unsigned char geno1 = 0;
                int buffer_geno;
                int u;
                //std::vector<int> genoVec4Markers(4);
                //test_bedfile.read((char*)(&genoVecTemp[0]),nbyteTemp*M);
                bool is_pass_qc = false;
                bool is_pass_vr = false;
                cout << "setgeno mark2" << endl;
                size_t snp_idx_new = 0;
                size_t snp_idx_vr = 0;
                //Mmafge1perc = 0;
                for(int i = 0; i < m_m; i++){
                        geno_vec_one_marker_old.clear();
                        geno_vec_one_marker_old.reserve(nbyte_old);
                        geno_vec_one_marker_old.resize(nbyte_old);

                        test_bedfile.seekg(3+nbyte_old*i);
                        test_bedfile.read((char*)(&geno_vec_one_marker_old[0]),nbyte_old);
                        //printf("\nFile read is done: M: %zu, N: %zu, TotalByte %zu\n", M, N, genoVecTemp.size());
                        //cout << "Imputing missing genotypes and extracting the subset of samples with nonmissing genotypes and phenotypes\n";
        //              cout << "i is " << i << endl;

                        index_na.clear();
                //}
                        get_one_snp_geno_at_beginning(i, index_na, geno_vec_one_marker_old, freq, missing_rate, mac, allele_count, is_pass_qc, snp_idx_new, is_pass_vr, snp_idx_vr);

                        //std::cout << "freq " << freq << std::endl;
			                       //std::cout << "freq " << freq << std::endl;
                        //std::cout << "isPassQC " << isPassQC << std::endl;
                        if(is_pass_qc){

                                Std = std::sqrt(2*freq*(1-freq));
                                if(Std == 0){
                                        inv_std= 0;
                                } else {
                                        inv_std= 1/Std;
                                }
                                m_invstdv_vec0.push_back(inv_std);
                                m_allele_freq_vec0.push_back(freq);
                                m_number_of_markers_with_maf_ge_min_maf_to_construct_grm = m_number_of_markers_with_maf_ge_min_maf_to_construct_grm + 1;

                                m_mac_vec0.push_back(mac);
                                m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec.push_back(true);
                                snp_idx_new = snp_idx_new + 1;
                        }else{
                                m_markers_with_maf_ge_min_maf_to_construct_grm_ind_vec.push_back(false);
                        }

                        if(m_is_var_ratio){
                                if(is_pass_vr){
                                        Std = std::sqrt(2*freq*(1-freq));
                                        if(Std == 0){
                                                inv_std= 0;
                                        }else {
                                                inv_std= 1/Std;
                                        }
                                        m_invstdv_vec0_for_var_ratio.push_back(inv_std);
                                        m_allele_freq_vec0_for_var_ratio.push_back(freq);
                                        m_mac_vec0_for_var_ratio.push_back(mac);
                                        m_marker_index_vec0_for_var_ratio.push_back(i);
                                        snp_idx_vr = snp_idx_vr + 1;
                                        m_number_of_markers_var_ratio = m_number_of_markers_var_ratio + 1;
                                }
                        }


                        //m_OneSNP_Geno.clear();

                }//end for(int i = 0; i < M; i++){

                if( m_min_maf_to_construct_grm > 0 | m_max_missing_rate < 1){
                        cout << m_number_of_markers_with_maf_ge_min_maf_to_construct_grm << " markers with MAF >= " << m_min_maf_to_construct_grm << " and missing rate <= " << m_max_missing_rate  << endl;
                }
                //else{
                //      cout << M << " markers with MAF >= " << minMAFtoConstructGRM << endl;
                //}


                int num_of_geno_array_old = m_num_of_geno_array;
                if(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm % m_num_markers_of_each_array == 0){
                        m_num_of_geno_array = m_number_of_markers_with_maf_ge_min_maf_to_construct_grm / m_num_markers_of_each_array;
                        //genoVecofPointers.resize(numofGenoArray);
                        //cout << "size of genoVecofPointers: " << genoVecofPointers.size() << endl;

                }else{
                        m_num_of_geno_array = m_number_of_markers_with_maf_ge_min_maf_to_construct_grm/m_num_markers_of_each_array + 1;
                }
//              cout << " numofGenoArray "<< numofGenoArray << endl;
//              cout << " numofGenoArray_old "<< numofGenoArray_old << endl;
//              cout << " genoVecofPointers.size() "<< genoVecofPointers.size() << endl;
                if(m_num_of_geno_array < num_of_geno_array_old){

                        for (int i = m_num_of_geno_array; i < num_of_geno_array_old ; i++){
                                vector<unsigned char>().swap(*m_geno_vec_of_pointers[i]); // filtered out: free, but keep the slot so at() still throws
                                //genoVecofPointers[i] = new vector<unsigned char>;
                                //genoVecofPointers[i]->reserve(numMarkersofEachArray*ceil(float(Nnomissing)/4));
                        }
                }
//              cout << " genoVecofPointers.size() "<< genoVecofPointers.size() << endl;

                //genoVecofPointers.resize(MarkerswithMAFge_minMAFtoConstructGRM_indVec);

                m_invstdv_vec.clear();
                m_invstdv_vec.set_size(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm);
                m_allele_freq_vec.clear();
                m_allele_freq_vec.set_size(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm);
                m_mac_vec.clear();
                m_mac_vec.set_size(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm);
		                for(int i = 0; i < m_number_of_markers_with_maf_ge_min_maf_to_construct_grm; i++){

                        m_invstdv_vec[i] = m_invstdv_vec0.at(i);
                        m_allele_freq_vec[i] = m_allele_freq_vec0.at(i);
                        m_mac_vec[i] = m_mac_vec0.at(i);

                }
        if(m_is_var_ratio){
                m_invstdv_vec_for_var_ratio.clear();
                m_invstdv_vec_for_var_ratio.set_size(m_number_of_markers_var_ratio);
                m_allele_freq_vec_for_var_ratio.clear();
                m_allele_freq_vec_for_var_ratio.set_size(m_number_of_markers_var_ratio);
                m_mac_vec_for_var_ratio.clear();
                m_mac_vec_for_var_ratio.set_size(m_number_of_markers_var_ratio);
                m_marker_index_vec_for_var_ratio.clear();
                m_marker_index_vec_for_var_ratio.set_size(m_number_of_markers_var_ratio);
                for(int i = 0; i < m_number_of_markers_var_ratio; i++){
                        m_invstdv_vec_for_var_ratio[i] = m_invstdv_vec0_for_var_ratio.at(i);
                        m_allele_freq_vec_for_var_ratio[i] =m_allele_freq_vec0_for_var_ratio.at(i);
                        m_mac_vec_for_var_ratio[i] = m_mac_vec0_for_var_ratio.at(i);
                        m_marker_index_vec_for_var_ratio[i] = m_marker_index_vec0_for_var_ratio.at(i);
                }
        }

                test_bedfile.close();
//              cout << "setgeno mark5" << endl;
//              printAlleleFreqVec();
                //printGenoVec();
                //Get_Diagof_StdGeno();
//              cout << "setgeno mark6" << endl;
}//End Function



int NullGenoClass::get_m() const{
                return(m_m);
}

int NullGenoClass::get_number_of_markers_with_maf_ge_min_maf_to_construct_grm() const{
                return(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm);
}


int NullGenoClass::get_msub() const{
                return(m_msub);
}

int NullGenoClass::get_start_index() const{
                return(m_start_index);
}

int NullGenoClass::get_end_index() const{
                return(m_end_index);
}

int NullGenoClass::get_nnomissing() const{
                return(m_nnomissing);
}

int NullGenoClass::get_msub_maf_ge_min_maf_to_construct_grm_in() const{
                return(m_number_of_markers_with_maf_ge_min_maf_to_construct_grm);
}

int NullGenoClass::get_msub_maf_ge_min_maf_to_construct_grm_single_chr_in() const{
                return(m_msub_maf_ge_min_maf_to_construct_grm_single_chr);
}

void NullGenoClass::set_start_end_index_vec(arma::ivec & t_start_index_vec, arma::ivec & t_end_index_vec){

	m_start_index_vec = t_start_index_vec;
	m_end_index_vec = t_end_index_vec;

}

}	
