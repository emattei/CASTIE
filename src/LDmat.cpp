// This includes the main codes to connect C++ and R

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include <vector>
#include <cstdio>         // std::remove
#include <fstream>
#include <string.h>
// Currently, omp does not work well, will check it later
// error: SET_VECTOR_ELT() can only be applied to a 'list', not a 'character'
// remove all Rcpp::List to check if it works
// #include <omp.h>
// // [[Rcpp::plugins(openmp)]]]

#include "LDmat.hpp"
#include "Main.hpp"
#include "UTIL.hpp"
#include "genotype_index.hpp"

#include <Rcpp.h>


std::ofstream g_out_file_single_ld_mat;
std::string g_output_file_prefix_single_ld_mat;

// global variables for analysis
std::string g_impute_method_ld_mat;      // "mean", "minor", or "drop", //drop is not allowed
double g_dosage_zerod_mac_cutoff_ld_mat;
double g_dosage_zerod_cutoff_ld_mat;

double g_missing_rate_cutoff_ld_mat;
double g_max_maf_limit_ld_mat;
//unsigned int g_omp_num_threads;
double g_marker_min_maf_cutoff_ld_mat;
double g_marker_min_mac_cutoff_ld_mat;
double g_marker_min_info_cutoff_ld_mat;

unsigned int g_region_max_markers_cutoff_ld_mat;   // maximal number of markers in one chunk, only used for region-based analysis to reduce memory usage


// [[Rcpp::export]]
void setGlobalVarsInCPP_LDmat(std::string t_impute_method,
                               double t_dosage_zerod_cutoff,
                               double t_dosage_zerod_MAC_cutoff,

                	       double t_missing_cutoff,
			       double t_maxMAFLimit,

                               double t_min_maf_marker,
                               double t_min_mac_marker,
                               double t_min_info_marker,
			       unsigned int t_max_markers_region, 
			       
			       std::string t_outputFile)
{
  g_impute_method_ld_mat = t_impute_method;
  g_dosage_zerod_cutoff_ld_mat = t_dosage_zerod_cutoff;
  g_dosage_zerod_mac_cutoff_ld_mat = t_dosage_zerod_MAC_cutoff;

  g_missing_rate_cutoff_ld_mat = t_missing_cutoff;
  g_max_maf_limit_ld_mat = t_maxMAFLimit;

  g_marker_min_maf_cutoff_ld_mat = t_min_maf_marker;
  g_marker_min_mac_cutoff_ld_mat = t_min_mac_marker;
  g_marker_min_info_cutoff_ld_mat = t_min_info_marker;
  g_region_max_markers_cutoff_ld_mat = t_max_markers_region;

  g_output_file_prefix_single_ld_mat = t_outputFile + ".marker_info.txt";

}

// [[Rcpp::export]]
void LDmatRegionInCPP(
                           std::string t_genoType,     // "PLINK", "BGEN"
                           std::vector<std::string> & t_genoIndex_prev,
                           std::vector<std::string> & t_genoIndex,
                           arma::mat & annoIndicatorMat,
                           std::string t_outputFile,
			   unsigned int t_n,           // sample size
                           bool t_isImputation,
                           std::vector<std::string> & annoStringVec,
                           std::string regionName) 
{
  TempFileGuard chunk_files; // the .bin chunk files below, removed also when this call throws
  //create the output list
  //arma::vec timeoutput1 = getTime();
  unsigned int q0 = t_genoIndex.size();                 // number of markers (before QC) in one region
  unsigned int q = q0;
  std::vector<std::string> marker_vec(q);
  std::vector<std::string> chr_vec(q);  // marker IDs
  std::vector<std::string> pos_vec(q);  // marker IDs
  std::vector<std::string> ref_vec(q);  // marker IDs
  std::vector<std::string> alt_vec(q);  // marker IDs
  std::vector<double> alt_counts_vec(q, arma::datum::nan);    // allele counts of ALT allele.
  std::vector<double> imputation_info_vec(q, arma::datum::nan);    // imputation info of ALT allele.
  std::vector<double> missing_rate_vec(q, arma::datum::nan);
  std::vector<double> alt_freq_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<std::string> info_vec(q);    // marker information: CHR:POS:REF:ALT
  std::vector<double> mac_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<double> maf_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.
  std::vector<uint32_t> n_vec(q, arma::datum::nan);      // allele frequencies of ALT allele, this is not always < 0.5.

  unsigned int m1 = g_region_max_markers_cutoff_ld_mat;     // number of markers in all chunks expect for the last chunk
  std::vector<unsigned int> m_pass_cv_vec;
  arma::vec g_vec(t_n);
  arma::vec g_zero_vec(t_n);
  std::vector<uint> index_zero_vec;
  std::vector<uint> index_non_zero_vec;
  unsigned int nchunks = 0; //number of chunks
  unsigned int ichunk = 0; //ith chunk
  unsigned int i1_in_chunk = 0; //i1th marker in ith chunk
  unsigned int i1 = 0;    // index of Markers (non-URV)
  unsigned int jm;
  std::vector<uint32_t> location_m_p1_mat;
  std::vector<uint32_t> location_n_p1_mat;
  std::vector<double> value_p1_mat;

  for(unsigned int i = 0; i < q0; i++)
  {
    // marker-level information
    double alt_freq, alt_counts, missing_rate, impute_info;
    std::vector<uint32_t> index_for_missing;
    std::string chr, ref, alt, marker;
    uint32_t pd;
    bool flip = false;
    bool is_output_index_for_missing = true;
    bool is_only_output_non_zero = false;
    g_vec.resize(t_n);
    g_vec.zeros();
    uint64_t g_index, g_index_prev;
    parse_genotype_indices(t_genoType, t_genoIndex_prev, t_genoIndex, i, g_index_prev, g_index);

    bool is_read_marker = unified_get_one_marker(t_genoType, g_index_prev, g_index, ref, alt, marker, pd, chr, alt_freq, alt_counts, missing_rate, impute_info,
                                          is_output_index_for_missing, // bool t_isOutputIndexForMissing,
                                          index_for_missing,
                                          is_only_output_non_zero, // bool t_isOnlyOutputNonZero,
                                          index_non_zero_vec,
                                          g_vec,
                                          t_isImputation);



    if(!is_read_marker){
      std::cout << "ERROR: Reading " <<  i << "th marker failed." << std::endl;
      break;
    }
    std::string pds = std::to_string(pd);
    std::string info = chr+":"+std::to_string(pd)+":"+ref+":"+alt;

    double maf = std::min(alt_freq, 1 - alt_freq);
    double w0;
    double mac = maf * 2 * t_n * (1 - missing_rate);   // checked on 08-10-2021
    flip = impute_geno_and_flip(g_vec, alt_freq, alt_counts, index_for_missing, g_impute_method_ld_mat, g_dosage_zerod_cutoff_ld_mat, g_dosage_zerod_mac_cutoff_ld_mat, mac, index_zero_vec, index_non_zero_vec);
    arma::uvec index_zero_vec_arma, index_non_zero_vec_arma;
    maf = std::min(alt_freq, 1 - alt_freq);
    mac = std::min(alt_counts, t_n *2 - alt_counts);
    chr_vec.at(i) = chr;
    pos_vec.at(i) = pds;
    if(flip){	
	ref_vec.at(i) = alt;
	alt_vec.at(i) = ref;
    }else{	    
        ref_vec.at(i) = ref;
        alt_vec.at(i) = alt;
    }
    
    marker_vec.at(i) = marker;             // marker IDs
    alt_freq_vec.at(i) = alt_freq;           // allele frequencies of ALT allele, this is not always < 0.5.
    missing_rate_vec.at(i) = missing_rate;
    maf_vec.at(i) = maf;
    mac_vec.at(i) = mac;
    n_vec.at(i) = t_n;
    imputation_info_vec.at(i) = impute_info;
    info_vec.at(i) = info;                 // marker information: CHR:POS:REF:ALT

   if((missing_rate > g_missing_rate_cutoff_ld_mat) || (maf > g_max_maf_limit_ld_mat) || (maf < g_marker_min_maf_cutoff_ld_mat) || (mac < g_marker_min_mac_cutoff_ld_mat) || (impute_info < g_marker_min_info_cutoff_ld_mat)){
	       continue;
   }else{
    alt_counts_vec.at(i) = alt_counts;
    index_non_zero_vec_arma = arma::conv_to<arma::uvec>::from(index_non_zero_vec);
    location_m_p1_mat.insert(std::end(location_m_p1_mat), index_non_zero_vec.size(), i1_in_chunk);
    location_n_p1_mat.insert(std::end(location_n_p1_mat), std::begin(index_non_zero_vec), std::end(index_non_zero_vec));
    index_non_zero_vec.clear();
    arma::vec g_vec_non_zero = g_vec(index_non_zero_vec_arma);
    typedef std::vector<double> Stdvec;
    Stdvec g_vec_non_zero_stdvec = arma::conv_to< Stdvec >::from(g_vec_non_zero);
    value_p1_mat.insert(std::end(value_p1_mat), std::begin(g_vec_non_zero_stdvec), std::end(g_vec_non_zero_stdvec));   
    g_vec_non_zero_stdvec.clear(); 
    i1 += 1;
    i1_in_chunk += 1;
   }//continue; else


     if(i1_in_chunk == m1 ){
        std::cout << "In chunks 0-" << ichunk << ", " <<  i1 << " markers are included." << std::endl;
	int nonzero_size = location_m_p1_mat.size();
	arma::uvec location_m_p1_mat_arma =  arma::conv_to<arma::uvec>::from(location_m_p1_mat);
	arma::uvec location_n_p1_mat_arma =  arma::conv_to<arma::uvec>::from(location_n_p1_mat);

	arma::umat location_p1_mat_arma (2, location_m_p1_mat_arma.n_elem);
        location_p1_mat_arma.row(0) = location_m_p1_mat_arma.t();
	location_p1_mat_arma.row(1) = location_n_p1_mat_arma.t();
	arma::ivec value_p1_mat_arma =  arma::conv_to<arma::ivec>::from(value_p1_mat);
	arma::sp_imat p1_mat(location_p1_mat_arma, value_p1_mat_arma, i1_in_chunk, t_n);

	save_temp_matrix(p1_mat, t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + ".bin", chunk_files);
	value_p1_mat.clear();
	location_m_p1_mat.clear();
	location_n_p1_mat.clear();
        //P2Mat.save(t_outputFile + "_P2Mat_Chunk_" + std::to_string(ichunk) + ".bin");

        m_pass_cv_vec.push_back(m1);
        ichunk += 1;
        i1_in_chunk = 0;
        nchunks = nchunks + 1;
    }
    Rcpp::checkUserInterrupt();
  }// for(unsigned int i = 0; i < q0; i++)


  //the second last chunk
  if(i1_in_chunk != 0){
      std::cout << "In chunks 0-" << ichunk << ", " <<  i1 << " markers are included." << std::endl;
	int nonzero_size = location_m_p1_mat.size();
        arma::uvec location_m_p1_mat_arma =  arma::conv_to<arma::uvec>::from(location_m_p1_mat);
        arma::uvec location_n_p1_mat_arma =  arma::conv_to<arma::uvec>::from(location_n_p1_mat);
        arma::umat location_p1_mat_arma (2, location_m_p1_mat_arma.n_elem);
        location_p1_mat_arma.row(0) = location_m_p1_mat_arma.t();
        location_p1_mat_arma.row(1) = location_n_p1_mat_arma.t();
       
       	arma::ivec value_p1_mat_arma =  arma::conv_to<arma::ivec>::from(value_p1_mat);
        arma::sp_imat p1_mat(location_p1_mat_arma, value_p1_mat_arma, i1_in_chunk, t_n);
        save_temp_matrix(p1_mat, t_outputFile + "_P1Mat_Chunk_" + std::to_string(ichunk) + ".bin", chunk_files);
        value_p1_mat.clear();
        location_m_p1_mat.clear();
        location_n_p1_mat.clear();

    ichunk = ichunk + 1;
    //}
    m_pass_cv_vec.push_back(i1_in_chunk);
    nchunks = nchunks + 1;
    i1_in_chunk = 0;
  }


  int m_pass_cv_vecsize = m_pass_cv_vec.size();
  nchunks = m_pass_cv_vecsize;


  arma::imat var_mat;
//(i1, i1);
  var_mat.resize(i1, i1);
  //if(nchunks == 1){
  //  VarMat = P1Mat * (P1Mat.t());
  //}

  arma::sp_imat p1_mat; 
  arma::sp_imat p2_mat; 
  // the region includes more markers than limitation, so P1Mat and P2Mat have been put in hard drive
  if(nchunks >= 1)
  {
    int first_row = 0, first_col = 0, last_row = 0, last_col = 0;

    for(unsigned int index1 = 0; index1 < nchunks; index1++)
    {
      last_row = first_row + m_pass_cv_vec.at(index1) - 1;

      std::string p1_mat_file = t_outputFile + "_P1Mat_Chunk_" + std::to_string(index1) + ".bin";
 
      p1_mat.load(p1_mat_file);

       //P1Mat.print("P1Mat");

      if(p1_mat.n_cols == 0) continue;

      // off-diagonal sub-matrix
      for(unsigned int index2 = 0; index2 < index1; index2++)
      {
        std::cout << "Analyzing chunks (" << index1 << "/" << nchunks - 1 << ", " << index2 << "/" << nchunks - 1 << ")........" << std::endl;

        p2_mat.load(t_outputFile + "_P1Mat_Chunk_" + std::to_string(index2) + ".bin");
       //P2Mat.print("P2Mat");

        if(p2_mat.n_cols == 0) continue;
        arma::sp_imat off_var_mat = p1_mat * (p2_mat.t());
         
	last_col = first_col + m_pass_cv_vec.at(index2) - 1;

        var_mat.submat(first_row, first_col, last_row, last_col) = off_var_mat;
        var_mat.submat(first_col, first_row, last_col, last_row) = off_var_mat.t();
        first_col = last_col + 1;
      }

      // diagonal sub-matrix
      last_col = first_col + m_pass_cv_vec.at(index1) - 1;
      std::cout << "Analyzing chunks (" << index1 << "/" << nchunks - 1 << ", " << index1 << "/" << nchunks - 1 << ")........" << std::endl;
      //std::cout << "P2Mat.n_cols " << P2Mat.n_cols << std::endl;
      p2_mat.load(t_outputFile + "_P1Mat_Chunk_" + std::to_string(index1) + ".bin");

      arma::sp_imat diag_var_mat = p1_mat * (p2_mat.t());

      var_mat.submat(first_row, first_col, last_row, last_col) = diag_var_mat;

      first_row = last_row + 1;
      first_col = 0;
      Rcpp::checkUserInterrupt();
    }

    for(unsigned int index1 = 0; index1 < nchunks; index1++)
    {
      std::string p1_mat_file = t_outputFile + "_P1Mat_Chunk_" + std::to_string(index1) + ".bin";
      //std::string P2MatFile = t_outputFile + "_P2Mat_Chunk_" + std::to_string(index1) + ".bin";
      //const char* File2 = P2MatFile.c_str();
      remove_temp_file(p1_mat_file);
      //std::remove(File2);
    }

  }

  //VarMat.print("VarMat");
  if(!var_mat.save(t_outputFile + "_"+regionName+".txt", arma::coord_ascii)){
    Rcpp::stop("Could not write the output file " + t_outputFile + "_" + regionName + ".txt");
  }
  var_mat.clear();

  write_outfile_single_ld_mat(chr_vec,
		  pos_vec,
		  ref_vec,
		  alt_vec,
		  info_vec,
		  alt_counts_vec,
		  missing_rate_vec,
		  n_vec,
		  regionName);
}


void write_outfile_single_ld_mat(
                        std::vector<std::string> & t_chr_vec,
                        std::vector<std::string> & t_pos_vec,
                        std::vector<std::string> & t_ref_vec,
                        std::vector<std::string> & t_alt_vec,
			std::vector<std::string> & t_info_vec,
                        std::vector<double> & t_alt_counts_vec,
                        std::vector<double> & t_missing_rate_vec,
                        std::vector<uint32_t> & t_n_vec,
			std::string t_region_name
){
	
  int numtest = 0;
  for(unsigned int k = 0; k < t_chr_vec.size(); k++){
    if(!std::isnan(t_alt_counts_vec.at(k))){
      g_out_file_single_ld_mat << t_chr_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_pos_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_ref_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_alt_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_alt_counts_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_n_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_missing_rate_vec.at(k);
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << t_region_name;
      g_out_file_single_ld_mat << "\t";
      g_out_file_single_ld_mat << numtest;
      g_out_file_single_ld_mat << "\n";
      numtest = numtest + 1;
    }	    
  }
}


// [[Rcpp::export]]
bool openOutfile_single_LDmat(bool isappend){
      bool isopen;
      // A stream left open by a failed run would make open() fail; close it first.
      closeOutfile_single_LDmat(false);
      if(!isappend){
        g_out_file_single_ld_mat.open(g_output_file_prefix_single_ld_mat.c_str());
	isopen = g_out_file_single_ld_mat.is_open();
	if(isopen){	    
          g_out_file_single_ld_mat << "CHR\tPOS\tMajor_Allele\tMinor_Allele\tMAC\tN\tMissing_rate\tSet\tIndex\n";
         }
       }else{
         g_out_file_single_ld_mat.open(g_output_file_prefix_single_ld_mat.c_str(), std::ofstream::out | std::ofstream::app);
         isopen = g_out_file_single_ld_mat.is_open();
       }
       return(isopen);
}


// [[Rcpp::export]]
void flushOutfile_single_LDmat(){
  // a chunk's rows must be on disk before R records the chunk as done in the index
  if(g_out_file_single_ld_mat.is_open() && g_out_file_single_ld_mat.flush().fail()) Rcpp::stop("Could not write the output file " + g_output_file_prefix_single_ld_mat);
}


// [[Rcpp::export]]
void closeOutfile_single_LDmat(bool t_commit = false){
  if(g_out_file_single_ld_mat.is_open()){
    g_out_file_single_ld_mat.close();
    // only the success close (t_commit) raises: a close on failure must not replace the error that caused it
    if(t_commit && g_out_file_single_ld_mat.fail()) Rcpp::stop("Could not write the output file " + g_output_file_prefix_single_ld_mat);
  }
}
