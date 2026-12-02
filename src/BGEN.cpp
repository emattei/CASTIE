// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// [[Rcpp::depends(BH)]]

#include <cstring>
#include <cstdio>
#include <vector>
#include <string>
#include <iostream>
#include <sstream>
#include <fstream>
#include <map>
#include <set>
#include <numeric>
#include <utility>
#include <stdexcept>
#include <memory>
#include <time.h>
#include <stdint.h>
#include <zlib.h>


// #include <boost/iostreams/filter/zstd.hpp>
// #include "zstd.h"
// #include <boost/date_time.hpp>

#include <Rcpp.h>
#include "BGEN.hpp"
#include <sys/stat.h>

namespace bgen {

// Read exactly n bytes: a short read means a truncated or malformed file.
static void read_exact(FILE *t_f, void *t_buf, size_t t_n, const char *t_what)
{
  if (fread(t_buf, 1, t_n, t_f) != t_n)
    Rcpp::stop("The BGEN file is truncated or malformed: cannot read %s.", t_what);
}

// Bytes left after the current position, to check a length read from the file before allocating it.
static uint64_t bytes_left(FILE *t_f)
{
  struct stat st;
  long pos = ftell(t_f);
  if (pos < 0 || fstat(fileno(t_f), &st) != 0 || pos > st.st_size) return 0;
  return st.st_size - pos;
}

static std::string read_string(FILE *t_f, uint64_t t_n, const char *t_what)
{
  if (t_n > bytes_left(t_f))
    Rcpp::stop("The BGEN file is truncated or malformed: %s is longer than the rest of the file.", t_what);
  std::string s(t_n, '\0');
  read_exact(t_f, &s[0], t_n, t_what);
  return s;
}

BgenClass::BgenClass(std::string t_bgen_file_name,
                     std::string t_bgen_file_index,
                     std::vector<std::string>  t_sample_in_bgen,
                     std::vector<std::string>  t_sample_in_model,
                     bool t_is_sparse_dosage_in_bgen,
                     bool t_is_dropmissingdosages_in_bgen,
                     std::string t_allele_order)      // added by Wenjian Bi on 03/14/2021: "ref-first" or "alt-first"
{
  try {
    set_bgen_obj(t_bgen_file_name,
               t_bgen_file_index,
               t_sample_in_bgen);
    set_pos_sample_in_bgen(t_sample_in_model);
  } catch (...) { close_geno_file(); throw; }  // a throwing constructor never runs the destructor
  
  set_is_drop_missing_dosages_in_bgen(t_is_dropmissingdosages_in_bgen);
  
  set_is_sparse_dosage_in_bgen(t_is_sparse_dosage_in_bgen);
  m_allele_order = t_allele_order;
}


void BgenClass::set_bgen_obj(const std::string t_bgen_file_name,
                           const std::string t_bgen_file_index,
                           std::vector<std::string> & t_sample_in_bgen)
{
  m_is_query = false;
  if(t_bgen_file_index == ""){
    m_is_query = false;
    std::cout << "no index file for bgen is provided" << std::endl;
  }  
  
  /****code from BOLT-LMM v2.3.4***/
  
  /********** READ HEADER v1.2**********/
  //m_ibgenFile.open(m_bgenFile.c_str(), std::ios::binary);
  m_fin = fopen(t_bgen_file_name.c_str(), "rb");
  if (!m_fin) Rcpp::stop("Cannot open the BGEN file %s.", t_bgen_file_name);
  //chr offset; m_ibgenFile.read(&offset, 4, 1); //cout << "offset: " << offset << endl;
  uint32_t offset; read_exact(m_fin, &offset, 4, "the header offset"); //cout << "offset: " << offset << endl;
  uint32_t l_h; read_exact(m_fin, &l_h, 4, "the header length"); //cout << "L_H: " << L_H << endl;
  if (l_h < 20) Rcpp::stop("The BGEN header length is %d; it must be at least 20.", l_h);
  
  read_exact(m_fin, &m_m0, 4, "the number of variants"); std::cout << "snpBlocks (Mbgen): " << m_m0 << std::endl;
  assert(m_M0 != 0);
  //unsigned int Nbgen; fread(&Nbgen, 4, 1, m_fin); std::cout << "samples (Nbgen): " << Nbgen << std::endl;
  read_exact(m_fin, &m_n0, 4, "the number of samples"); std::cout << "samples (Nbgen): " << m_n0 << std::endl;
  unsigned int m_nsample = t_sample_in_bgen.size();
  m_sample_in_bgen = t_sample_in_bgen;
  if (m_n0 != m_nsample)
    Rcpp::stop("Number of samples in BGEN header (%d) does not match sample file (%d).", m_n0, m_nsample);
  char magic[5]; read_exact(m_fin, magic, 4, "the magic number"); magic[4] = '\0'; //cout << "magic bytes: " << string(magic) << endl;
  fseek(m_fin, l_h-20, SEEK_CUR); //cout << "skipping L_H-20 = " << L_H-20 << " bytes (free data area)" << endl;
  uint32_t flags; read_exact(m_fin, &flags, 4, "the header flags"); //cout << "flags: " << flags << endl;
  uint32_t compressed_snp_blocks = flags&3; std::cout << "CompressedSNPBlocks: " << compressed_snp_blocks << std::endl;
  if (compressed_snp_blocks != 1)
    Rcpp::stop("BGEN compression %d is not supported: only zlib-compressed (1) BGEN files can be read.", compressed_snp_blocks);
  uint32_t Layout = (flags>>2)&0xf; std::cout << "Layout: " << Layout << std::endl;
  if (Layout != 2)  // getOneMarker reads layout 2 records only
    Rcpp::stop("BGEN layout %d is not supported: only layout 2 (BGEN v1.2 and v1.3) can be read.", Layout);
  fseek(m_fin, offset+4, SEEK_SET);
}


void BgenClass::set_pos_sample_in_bgen(std::vector<std::string> & t_sample_in_model)
{
  std::cout << "Setting position of samples in Bgen files...." << std::endl;	  
  m_n = t_sample_in_model.size();
  
  // updated by BWJ on 03/14/2021
  
  Rcpp::CharacterVector sample_in_bgen(m_n0);
  for(uint32_t i = 0; i < m_n0; i++)
    sample_in_bgen(i) = m_sample_in_bgen.at(i);
  
  Rcpp::CharacterVector sample_in_model(m_n);
  for(uint32_t i = 0; i < m_n; i++)
    sample_in_model(i) = t_sample_in_model.at(i);
  
  Rcpp::IntegerVector pos_sample_in_bgen = Rcpp::match(sample_in_model, sample_in_bgen);
  for(uint32_t i = 0; i < m_n; i++){
    if(Rcpp::IntegerVector::is_na(pos_sample_in_bgen.at(i)))
      Rcpp::stop("At least one subject requested is not in BGEN file.");
  }
  
  Rcpp::IntegerVector pos_sample_in_model = Rcpp::match(sample_in_bgen, sample_in_model);
  m_pos_sample_in_model.resize(m_n0);
  for(uint32_t i = 0; i < m_n0; i++){
    if(Rcpp::IntegerVector::is_na(pos_sample_in_model.at(i))){
      m_pos_sample_in_model.at(i) = -1;
    }else{
      m_pos_sample_in_model.at(i) = pos_sample_in_model.at(i) - 1;   // convert "starting from 1" to "starting from 0"
    }
    //std::cout << "m_posSampleInModel.at(i) " << i << " " << m_posSampleInModel.at(i) << std::endl; 
  }
  
  // end of the update on 03/14/2021
}


void BgenClass::parse_layout2(unsigned char *t_buf, uint t_buf_len, const unsigned char *t_z_buf, uint t_z_buf_len,std::string & t_snp_name,arma::vec & t_dosages, double & t_ac, double & t_af, 
                       std::vector<uint> & t_indexfor_missing, 
                       double & t_info, std::vector<uint> & t_index_non_zero, bool t_is_imputation) {
 
  //arma::vec timeoutput0 = getTime();
       
  uLongf dest_len = t_buf_len;
  if (uncompress(t_buf, &dest_len, t_z_buf, t_z_buf_len) != Z_OK || dest_len != t_buf_len)
    Rcpp::stop("Cannot decompress the genotype probabilities of BGEN variant %s.", t_snp_name);
  
  unsigned char *buf_at = t_buf;
  uint n = buf_at[0]|(buf_at[1]<<8)|(buf_at[2]<<16)|(buf_at[3]<<24); buf_at += 4;
  
  if (n != m_n0)
    Rcpp::stop("BGEN variant %s has N = %d (mismatch with header block).", t_snp_name, n);
  uint k = buf_at[0]|(buf_at[1]<<8); buf_at += 2;
  if (k != 2U)
    Rcpp::stop("BGEN variant %s has K = %d alleles (non-bi-allelic).", t_snp_name, k);
  uint pmin = *buf_at; buf_at++;
  if (pmin != 2U)
    Rcpp::stop("BGEN variant %s has minimum ploidy = %d (not 2).", t_snp_name, pmin);
  uint pmax = *buf_at; buf_at++;
  if (pmax != 2U)
    Rcpp::stop("BGEN variant %s has maximum ploidy = %d (not 2).", t_snp_name, pmax);
  
  //arma::vec timeoutput1 = getTime(); 
  
  const unsigned char *ploidy_miss_bytes = buf_at;
//  std::cout << "N " << N << std::endl;
  for (uint i = 0; i < n; i++) {
    uint ploidy_miss = *buf_at; buf_at++;
    if (ploidy_miss != 2U && ploidy_miss != 130U)
      Rcpp::stop("BGEN variant %s has ploidy/missingness byte = %d (not 2 or 130).", t_snp_name, ploidy_miss);
  }


  /*
    }
*/




  uint phased = *buf_at; buf_at++;
  if (phased != 0U)
    Rcpp::stop("BGEN variant %s has Phased = %d (not 0).", t_snp_name, phased);
  uint b = *buf_at; buf_at++;
  if (b != 8U)
    Rcpp::stop("BGEN variant %s has B = %d bits (not 8).", t_snp_name, b);
  double lut[256];
  for (int i = 0; i <= 255; i++)
    lut[i] = i/255.0;

  //arma::vec timeoutput2 = getTime();

/*
  double sum_eij = 0, sum_fij_minus_eij2 = 0, sum_eij_sub = 0; // sum_fij_minus_eij2_sub = 0; // for INFO
  double p11,p10,dosage,eij,fij;  // p00, eijsub, fijsub
  dosages.clear();
  //dosages.reserve(m_N);
  if(!m_isSparseDosagesInBgen){
    dosages.set_size(m_N);
  }
  std::size_t missing_cnt = 0;
  //AC = 0; 

  for (unsigned int i = 0; i < N; i++) {
  
    if (ploidyMissBytes[i] != 130U){
      //bufAt += 2;
      p11 = lut[*bufAt]; bufAt++;
      p10 = lut[*bufAt]; bufAt++;
      //p00 = 1 - p11 - p10; //can remove
      dosage = 2*p11 + p10;
      eij = dosage;
      fij = 4*p11 + p10;
      sum_eij += eij;
      sum_fij_minus_eij2 += fij - eij*eij;
    
     if(m_AlleleOrder == "alt-first"){
            dosage = dosage;
      }else{
            dosage = 2-dosage;
      } 
        if(m_posSampleInModel[i] >= 0){
          if(!m_isSparseDosagesInBgen){
              dosages[m_posSampleInModel[i]] = dosage;
              if(dosage > 0){
                indexNonZero.push_back(m_posSampleInModel[i]);
//		AC = AC + (2 - dosage);
              }
          }else{
              if(dosage > 0){
                dosages.push_back(dosage);
                indexNonZero.push_back(m_posSampleInModel[i]);
              }
          }
          sum_eij_sub += eij;
        }
     }else if(ploidyMissBytes[i] == 130U){
        bufAt += 2;
        if(m_posSampleInModel[i] >= 0){
          indexforMissing.push_back(m_posSampleInModel[i]);
          ++missing_cnt;
          if(!m_isSparseDosagesInBgen){
            dosages[m_posSampleInModel[i]] = -1;
          }
        }
     }
  }	
*/	
    double sum_eij = 0, sum_fij_minus_eij2 = 0, sum_eij_sub = 0, sum_fij_minus_eij2_sub = 0; // for INFO
    double p11,p10,p00,dosage,eij,fij, eijsub, fijsub;
    t_dosages.clear();
    //dosages.resize(m_N);
    t_dosages.set_size(m_n);
    t_dosages.fill(arma::datum::nan);
    if(!m_is_sparse_dosages_in_bgen){
      //dosages.resize(m_N);
      t_dosages.set_size(m_n);
    }
    std::size_t missing_cnt = 0;
    double dosage_new;
    for (uint i = 0; i < n; i++) {
     //if(i == 1){std::cout << "ploidyMissBytes[i] " << ploidyMissBytes[i] << std::endl;}
     if (ploidy_miss_bytes[i] != 130U){
      //bufAt += 2;
      p11 = lut[*buf_at]; buf_at++;
      p10 = lut[*buf_at]; buf_at++;
      p00 = 1 - p11 - p10; //can remove
      dosage = 2*p11 + p10;

  //if(m_AlleleOrder == "alt-first"){
    //        dosage_new = dosage;
    //  }else{
           dosage_new = 2-dosage;
    //  }

        eij = dosage;
	uint ninzeroind = 0;
        if(m_pos_sample_in_model[i] >= 0){
        fij = 4*p11 + p10;
        sum_eij += eij;
        sum_fij_minus_eij2 += fij - eij*eij;
          if(!m_is_sparse_dosages_in_bgen){
              t_dosages[m_pos_sample_in_model[i]] = dosage_new;
              if(dosage_new > 0){
                t_index_non_zero.push_back(m_pos_sample_in_model[i]);
              }
          }else{
              if(dosage_new > 0){
                t_dosages[i] = dosage_new;
		ninzeroind = ninzeroind + 1;      
                t_index_non_zero.push_back(m_pos_sample_in_model[i]);
              }
          }
          sum_eij_sub += eij;
   }
     }else if(ploidy_miss_bytes[i] == 130U){
        buf_at += 2;
        if(m_pos_sample_in_model[i] >= 0){
          t_indexfor_missing.push_back(m_pos_sample_in_model[i]);
          ++missing_cnt;
          if(!m_is_sparse_dosages_in_bgen){
            t_dosages[m_pos_sample_in_model[i]] = -1;
          }
        }
     }
    }	  

   //arma::vec timeoutput3 = getTime();
   //printTime(timeoutput2, timeoutput3, "parse_layout2");
    //}
  //std::cout << "sum_eij_sub: " << sum_eij_sub << std::endl;
  
     //if(m_AlleleOrder == "alt-first"){
     //      AC = sum_eij_sub;
     // }else{
      	   t_ac = 2* ((double) (m_n - missing_cnt)) - sum_eij_sub;
            //dosage = 2-dosage;
      //}
   
  //AC = 2* ((double) (m_N - missing_cnt)) - sum_eij_sub;
  if(m_n == missing_cnt){
    t_af = 0;
  }else{
    t_af = t_ac/ 2/ ((double) (m_n - missing_cnt)) ;
  }
  
  //std::cout << "AC: " << AC << std::endl;
  double theta_hat = sum_eij / (2* (m_n - missing_cnt));
  //std::cout << "missing_cnt " << sum_eij << std::endl;
  if(t_is_imputation){
    t_info = theta_hat==0 || theta_hat==1 ? 1 :
    1 - sum_fij_minus_eij2 / (2*(m_n - missing_cnt)*theta_hat*(1-theta_hat));
    //std::cout << "info " << info << std::endl;
    //std::cout << "sum_fij_minus_eij2 / (2*(m_N - missing_cnt)*thetaHat*(1-thetaHat)); " << sum_fij_minus_eij2 / (2*(m_N - missing_cnt)*thetaHat*(1-thetaHat)) << std::endl;
  }else{
	t_info=1.0;
  }	  
//arma::vec timeoutput4 = getTime();
//}
//printTime(timeoutput0, timeoutput1, "time 0 to 1 parse_layout2");
//printTime(timeoutput1, timeoutput2, "time 1 to 2 parse_layout2");
//printTime(timeoutput2, timeoutput3, "time 2 to 3 parse_layout2");
//printTime(timeoutput3, timeoutput4, "time 3 to 4 parse_layout2"); 
//printTime(timeoutput3, timeoutput4, "time 3 to 4 Unified_getOneMarker");

}

void BgenClass::get_one_marker(uint64_t & t_g_index_prev,
			uint64_t & t_g_index,        // different meanings for different genoType
                                  std::string& t_ref,       // REF allele
                                  std::string& t_alt,       // ALT allele (should probably be minor allele, otherwise, computation time will increase)
                                  std::string& t_marker,    // marker ID extracted from genotype file
                                  uint32_t& t_pd,           // base position
                                  std::string& t_chr,       // chromosome
                                  double& t_alt_freq,        // frequency of ALT allele
                                  double& t_alt_counts,      // counts of ALT allele
                                  double& t_missing_rate,    // missing rate
                                  double& t_impute_info,     // imputation information score, i.e., R2 (all 1 for PLINK)
                                  bool & t_is_output_index_for_missing,               // if true, output index of missing genotype data
                                  std::vector<uint>& t_index_for_missing,     // index of missing genotype data
                                  bool & t_is_only_output_non_zero,                   // is true, only output a vector of non-zero genotype. (NOTE: if ALT allele is not minor allele, this might take much computation time)
                                  std::vector<uint>& t_index_for_non_zero,
                                  bool & t_is_bool_read,        // only used in BGEN, Wei, if you want, you can add details here.
				  arma::vec & t_dosages,
				  bool t_is_imputation)
{
  uint64_t pos_seek;

  
  if(t_g_index > 0){
    if(t_g_index_prev == 0){
          fseek(m_fin, t_g_index, SEEK_SET);
          //m_ibedFile.seekg(posSeek, ios_base::beg);
    }else{
	  pos_seek = t_g_index-t_g_index_prev;
          //posSeek = m_numBytesofEachMarker0 * (t_gIndex-t_gIndex_prev-1);
          if(pos_seek > 0){
                //m_ibedFile.seekg(posSeek, ios_base::cur);
                fseek(m_fin, pos_seek, SEEK_CUR);
          }
   }
  }


  //arma::vec timeoutput1 = getTime();	
  //if(t_gIndex > 0){
  //	  fseek(m_fin, t_gIndex, SEEK_SET);
  //}
  //arma::vec timeoutput2 = getTime();

  std::string snpid, rsid, chromosome, first_allele,second_allele ;
  uint32_t position;
  std::vector< std::string > alleles ;
  //std::vector< double > dosages;
  double ac, af, info;
  //std::vector<uint32_t> indexforMissing;
  //std::vector< unsigned int > indexNonZero;
  //
  t_index_for_missing.clear();
  t_index_for_non_zero.clear();
//arma::vec timeoutput3 = getTime();



  char snp_id[65536], rs_id[65536], chr_str[65536];
  uint16_t ls; size_t num_bool_read = fread(&ls, 2, 1, m_fin); // cout << "LS: " << LS << " " << std::flush;
  // bool isBoolRead;  // BWJ (2021-02-28): I think it will not be used since we currently use t_gIndex to specify bytes position. This bool value can still be outputted through a reference. If we are sure it is not useful any more, we can remove it.
  //Rcpp::List result ;
  if ( num_bool_read > 0 ) {
    // isBoolRead = true;
    t_is_bool_read = true;
    read_exact(m_fin, snp_id, ls, "a variant ID"); snp_id[ls] = '\0'; // 
    ushort lr; read_exact(m_fin, &lr, 2, "an rsID length"); // cout << "LR: " << LR << " " << std::flush;
    read_exact(m_fin, rs_id, lr, "an rsID"); rs_id[lr] = '\0'; // cout << "rsID: " << string(rsID) << " " << std::flush;
    rsid = std::string(rs_id)=="." ? snp_id : rs_id;
    //std::string SNPID = string(snpID);
    
    ushort lc; read_exact(m_fin, &lc, 2, "a chromosome length"); // cout << "LC: " << LC << " " << std::flush;
    read_exact(m_fin, chr_str, lc, "a chromosome"); chr_str[lc] = '\0';
    chromosome  = std::string(chr_str);
    
    uint physpos; read_exact(m_fin, &physpos, 4, "a position"); // cout << "physpos: " << physpos << " " << std::flush;
    position = physpos;
    uint16_t k; 
    read_exact(m_fin, &k, 2, "a number of alleles"); 
    if (k != 2)
      Rcpp::stop("BGEN variant %s has %d alleles: only bi-allelic variants are supported.", rsid, k);
    uint la; read_exact(m_fin, &la, 4, "an allele length"); // cout << "LA: " << LA << " " << std::flush;
    first_allele = read_string(m_fin, la, "an allele");
    uint lb; read_exact(m_fin, &lb, 4, "an allele length"); // cout << "LB: " << LB << " " << std::flush;
    second_allele = read_string(m_fin, lb, "an allele");
    uint c; read_exact(m_fin, &c, 4, "a compressed length"); //cout << "C: " << C << endl;
    if (c <= 4 || c > bytes_left(m_fin))  // C counts D and the compressed data
      Rcpp::stop("The BGEN file is truncated or malformed: variant %s has compressed length %d, outside the rest of the file.", rsid, c);
    if (c > m_z_buf.size()) m_z_buf.resize(c-4);
    //std::cout << "m_zBuf.size() " << m_zBuf.size() << std::endl;
    uint D; read_exact(m_fin, &D, 4, "an uncompressed length"); //cout << "D: " << D << endl;
    uint64_t expected_d = 10 + 3 * (uint64_t)m_n0;  // the only encoding parse_layout2 decodes: 8-bit unphased diploid bi-allelic
    if (D != expected_d)
      Rcpp::stop("BGEN variant %s has probability data length %d, not %d (8-bit unphased diploid bi-allelic data).", rsid, D, expected_d);
    m_z_buf_lens = c-4; m_buf_lens = D;
    read_exact(m_fin, &m_z_buf[0], c-4, "compressed genotype probabilities");
    ac = 0;
    af = 0;
    info = 0;
    if (m_buf_lens > m_buf.size()) m_buf.resize(m_buf_lens); //fix the length
    //arma::vec timeoutput3a = getTime();

    parse_layout2(&m_buf[0], m_buf_lens, &m_z_buf[0], m_z_buf_lens, rsid, t_dosages, ac, af, t_index_for_missing, info, t_index_for_non_zero, t_is_imputation);
    //arma::vec timeoutput3 = getTime();
//printTime(timeoutput1, timeoutput2, "time 1 to 2 Unified_getOneMarker");
//printTime(timeoutput2, timeoutput3, "time 2 to 3 Unified_getOneMarker");
//printTime(timeoutput3a, timeoutput3, "time 3a to 3 Unified_getOneMarker");
	

    // output
    // t_alt = first_allele;       // ALT allele (usually minor allele)
    // t_ref = second_allele;       // REF allele (usually major allele)
    t_alt = second_allele;  // default setting is "ref-first" (03-14-2021)
    t_ref = first_allele;
    t_marker = rsid;    // marker ID extracted from genotype file
    t_pd = position;           // base position
    t_chr = chromosome;       // chromosome
    t_alt_freq = af;        // frequency of ALT allele
    t_alt_counts = ac;      // counts of ALT allele
    t_impute_info = info;     // imputation information score, i.e., R2 (all 1 for PLINK)
    t_missing_rate = (double) t_index_for_missing.size() / (double) m_n;    // missing rate
    //t_indexForNonZero = indexNonZero;
   
    //std::cout << "indexNonZero.size() " << indexNonZero.size() << std::endl;
    //std::cout << "t_indexForNonZero.size() " << t_indexForNonZero.size() << std::endl;


    if(m_allele_order == "alt-first"){  // added by Wenjian Bi on 03/14/2021
      t_alt = first_allele;
      t_ref = second_allele;
      t_alt_freq = 1 - t_alt_freq;
      t_alt_counts = t_alt_freq * 2 * ((double)m_n - (double)t_index_for_missing.size());
      for(unsigned int i = 0; i < t_dosages.size(); i++)
        t_dosages.at(i) = 2 - t_dosages.at(i);
    }
    
  }else{
    // the R callers pass index offsets, so a missing record means the file is truncated or does not match its index
    Rcpp::stop("The BGEN file is truncated: no variant at byte %d.", t_g_index);
  }


/*
    // dosages.clear();
  // indexforMissing.clear();
  //return dosages;

  */
}


void BgenClass::set_is_sparse_dosage_in_bgen (bool t_is_sparse_dosage_in_bgen){
  m_is_sparse_dosages_in_bgen = t_is_sparse_dosage_in_bgen;
}

void BgenClass::set_is_drop_missing_dosages_in_bgen (bool t_is_dropmissingdosages_in_bgen){
  m_is_drop_missing_dosages_in_bgen = t_is_dropmissingdosages_in_bgen;
}

void BgenClass::close_geno_file(){
	if (m_fin) fclose(m_fin);
	m_fin = NULL;
}

}  
