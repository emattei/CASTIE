
// All C++ codes related to PLINK file manipulation

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include <boost/algorithm/string.hpp>
#include "PLINK.hpp"

#include <RcppArmadilloExtensions/sample.h> // sample
#include <string>

// make a global variable for future usage
// static PLINK::PlinkClass* ptr_gPLINKobj = NULL;

// ptr_gPLINKobj = new PLINK::PlinkClass(t_bimFile,
//                                       t_famFile,
//                                       t_bedFile,
//                                       t_SampleInModel);

namespace plink {

PlinkClass::PlinkClass(std::string t_bim_file,
                       std::string t_fam_file,
                       std::string t_bed_file,
                       //std::vector<std::string> t_SampleInModel,
                       std::string t_allele_order)
{
  try {
    set_plink_obj(t_bim_file, t_fam_file, t_bed_file);
  } catch (...) { close_geno_file(); throw; }  // a throwing constructor never runs the destructor
  //setPosSampleInPlink(t_SampleInModel);
  m_allele_order = t_allele_order;
}



// set PlinkClass by reading PLINK files
void PlinkClass::set_plink_obj(std::string t_bim_file,
                             std::string t_fam_file,
                             std::string t_bed_file)
{
  m_bim_file = t_bim_file;
  m_fam_file = t_fam_file;
  m_bed_file = t_bed_file;
  
  // setChrMaps();
  read_bim_file();
  read_fam_file();
  
  m_fin = fopen(t_bed_file.c_str(), "rb");
  if(!m_fin)
    Rcpp::stop("Cannot open the plink bed file %s.", t_bed_file);
  char magic_number[3];
  bool is_magic_read = fread(magic_number, 1, 3, m_fin) == 3;

/* 
  m_ibedFile.open(m_bedFile.c_str(), std::ios::binary);
  m_ibedFile.seekg(2);
  char magicNumber3;
  m_ibedFile.read(&magicNumber3, 1);
*/

  if(!is_magic_read || magic_number[2] != 1)
    Rcpp::stop("The third magic number of the plink bed file is not 00000001. Please use SNP-major plink (plink version >= 1.9) files.");
}

void PlinkClass::read_bim_file()
{
  std::cout << "Reading bim file...." << std::endl;
  std::ifstream bim(m_bim_file);
  if(!bim)
    Rcpp::stop("Cannot open the plink bim file %s.", m_bim_file);
  m_m0 = 0;
  std::string line;
  
  while(getline(bim, line)){
    m_m0++;
    std::vector<std::string> line_elements;
    boost::trim_if(line, boost::is_any_of("\t \r"));  // PLINK: fields split on any whitespace run
    boost::split(line_elements, line, boost::is_any_of("\t "), boost::token_compress_on);
    if(line_elements.size() < 6)
      Rcpp::stop("Line %d of the plink bim file %s has fewer than 6 columns.", m_m0, m_bim_file);
    
    m_chr.push_back(line_elements[0]);
    m_marker_in_plink.push_back(line_elements[1]);
    m_pd.push_back(std::stoi(line_elements[3]));
    std::transform(line_elements[4].begin(), line_elements[4].end(), line_elements[4].begin(), toupper);
    std::transform(line_elements[5].begin(), line_elements[5].end(), line_elements[5].begin(), toupper);
    m_alt.push_back(line_elements[4]);  // allele 1, usually minor allele, alt-first
    m_ref.push_back(line_elements[5]);  // allele 2, usually major allele
  }
  m_m = m_m0;
}

void PlinkClass::read_fam_file()
{
  std::cout << "Reading fam file...." << std::endl;
  std::ifstream fam(m_fam_file);
  if(!fam)
    Rcpp::stop("Cannot open the plink fam file %s.", m_fam_file);
  m_n0 = 0;
  std::string line;
  while(getline(fam, line)){
    m_n0 ++;
    std::vector<std::string> line_elements;
    boost::trim_if(line, boost::is_any_of("\t \r"));
    boost::split(line_elements, line, boost::is_any_of("\t "), boost::token_compress_on);
    if(line_elements.size() < 2)
      Rcpp::stop("Line %d of the plink fam file %s has fewer than 2 columns.", m_n0, m_fam_file);
    m_sample_in_plink.push_back(line_elements[1]);  // put IID to m_SampleInPlink
  }
  m_n = m_n0;
  m_num_bytes_of_each_marker0 = (m_n0 + 3) / 4;
  m_one_marker_g4.reserve(m_num_bytes_of_each_marker0);  
  m_one_marker_g4.resize(m_num_bytes_of_each_marker0);
} 


void PlinkClass::set_pos_sample_in_plink(std::vector<std::string> & t_sample_in_model)
{
  std::cout << "Setting position of samples in PLINK files...." << std::endl;
  m_n = t_sample_in_model.size();
  m_num_bytes_of_each_marker = (m_n + 3) / 4;
  
  // convert from std::vector<std::string> to Rcpp::CharacterVector
  Rcpp::CharacterVector sample_in_model(m_n);
  for(uint32_t i = 0; i < m_n; i++)
    sample_in_model(i) = t_sample_in_model.at(i);
  
  // convert from std::vector<std::string> to Rcpp::CharacterVector
  uint32_t n_plink = m_sample_in_plink.size();
  Rcpp::CharacterVector sample_in_plink(n_plink);
  for(uint32_t i = 0; i < n_plink; i++)
    sample_in_plink(i) = m_sample_in_plink.at(i);
    
  // Rcpp::match is much faster than loop
  Rcpp::IntegerVector pos_sample_in_plink = Rcpp::match(sample_in_model, sample_in_plink);
  m_pos_sample_in_plink.resize(m_n);
  for(uint32_t i = 0; i < m_n; i++){
    if(Rcpp::IntegerVector::is_na(pos_sample_in_plink.at(i)))
      Rcpp::stop("At least one subject requested is not in Plink file.");
    m_pos_sample_in_plink.at(i) = pos_sample_in_plink.at(i) - 1;   // convert "starting from 1" to "starting from 0"
    //std::cout << "m_posSampleInPlink.at(i) " << i << " " << m_posSampleInPlink.at(i) << std::endl;
     }


}

// std::vector<uint32_t> PlinkClass::getPosMarkerInPlink(std::vector<std::string> t_MarkerReqstd)
// {
//   int M = t_MarkerReqstd.size();
//   std::vector<uint32_t> posMarkerInPlink;
//   for(int i = 0; i < M; i++){
//     std::string marker = t_MarkerReqstd.at(i);
//     auto pos = std::find(m_MarkerInPlink.begin(), m_MarkerInPlink.end(), marker);
//     if(pos != m_MarkerInPlink.end()){
//       posMarkerInPlink.push_back(pos - m_MarkerInPlink.begin());
//     }else{
//       Rcpp::warning("Marker %s is not found in plink file.", marker);
//     }
//   }
//   return posMarkerInPlink;
// }

void PlinkClass::close_geno_file(){
        if (m_fin) fclose(m_fin);
        m_fin = NULL;
	//m_ibedFile.close();
}


void PlinkClass::get_one_marker(uint64_t & t_g_index_prev,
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
                                   bool & t_is_only_output_non_zero,                   // if true, only output a vector of non-zero genotype. (NOTE: if ALT allele is not minor allele, this might take much computation time)
                                   std::vector<uint>& t_index_for_non_zero,     // only used when t_isOnlyOutputNonZero = TRUE
                                   bool & t_is_true_genotype,    // only used in PLINK. check m_genoMaps for details about the genotype mapping in PLINK.
				   arma::vec & t_one_marker_g1)
				   //std::vector<double>& OneMarkerG1)
{		
  int sum = 0;
  int num_missing = 0;
  
  //std::vector<double> OneMarkerG1;
 //arma::vec timeoutput1 = getTime(); 
  // t_isTrueGenotype = FALSE is used only when calculating GRM
  if(!t_is_true_genotype){
    if(t_is_output_index_for_missing)
      Rcpp::stop("Check PlinkClass::getOneMarker, if t_isTrueGenotype = FALSE, then t_isOutputIndexForMissing should be FALSE.");
    if(t_is_only_output_non_zero)
      Rcpp::stop("Check PlinkClass::getOneMarker, if t_isTrueGenotype = FALSE, then t_isOnlyOutputNonZero should be FALSE.");
  }
 
  // Absolute seek: t_gIndex_prev is not always the marker read last (marker 0, decreasing indices)
  uint64_t pos_seek = 3 + m_num_bytes_of_each_marker0 * t_g_index;
  if(fseeko(m_fin, pos_seek, SEEK_SET) != 0)
    Rcpp::stop("Cannot seek to marker %d in plink bed file %s.", t_g_index + 1, m_bed_file);
  //m_ibedFile.seekg(posSeek);
  //m_ibedFile.read((char*)(&m_OneMarkerG4[0]), m_numBytesofEachMarker0);
  if(fread((char*)(&m_one_marker_g4[0]), 1, m_num_bytes_of_each_marker0 , m_fin) != m_num_bytes_of_each_marker0)
    Rcpp::stop("The plink bed file %s is truncated: it ends before marker %d.", m_bed_file, t_g_index + 1);

  t_index_for_missing.clear();
  t_index_for_non_zero.clear();
  
  t_marker = m_marker_in_plink[t_g_index];
  t_pd = m_pd[t_g_index];
  t_chr = m_chr[t_g_index];
  
  std::map<int8_t, int8_t> geno_maps;
  
  if(m_allele_order == "alt-first"){
    t_ref = m_ref[t_g_index];
    t_alt = m_alt[t_g_index];
    geno_maps = m_geno_maps_alt_first;
  }
    
  if(m_allele_order == "ref-first"){
    t_ref = m_alt[t_g_index];
    t_alt = m_ref[t_g_index];
    geno_maps = m_geno_maps_ref_first;
  }
 //arma::vec timeoutput2 = getTime();
  uint j = 0; 
  for(uint32_t i = 0; i < m_n; i++)
  {
    uint32_t ind = m_pos_sample_in_plink[i];             // C++ start from 0
    unsigned char buffer_g4 = m_one_marker_g4[ind/4];    // unsigned char: 1 byte for 4 genotypes (4 samples)
    int buffer_g1;                                     // int: 1 genotype (1 sample)
    
    // https://www.cog-genomics.org/plink/1.9/formats#bed
    get_genotype(&buffer_g4, ind%4, buffer_g1);          // bufferG4 -> bufferG1
    
    switch(buffer_g1){
    case HOM_REF: break;
    case HET: sum+=1; break;
    case HOM_ALT: sum+=2; break;
    case MISSING: num_missing++; if(t_is_output_index_for_missing){t_index_for_missing.push_back(i);} break;  
    }
    
    
    
    if(t_is_true_genotype)
      buffer_g1 = geno_maps[buffer_g1];


    if(buffer_g1 > 0){
      t_index_for_non_zero.push_back(i);	    
    }	    
    if(t_is_only_output_non_zero){
      if(buffer_g1 > 0){
        t_one_marker_g1[j] = buffer_g1;
	j = j + 1;
      }
    }else{
      t_one_marker_g1[i] = buffer_g1;
    }
  }
  
 //arma::vec timeoutput3 = getTime();
  int count = m_n - num_missing;
  t_missing_rate = (double)num_missing / (double)m_n;
  t_impute_info = 1;
  t_alt_counts = (double)sum;

  if(count > 0){
        t_alt_freq = t_alt_counts/ (double)count / 2;
  }else{
        t_alt_freq = 0;
  }
  
  // updated on 03/14/2021
  if(m_allele_order == "ref-first"){
    t_alt_freq = 1 - t_alt_freq;
    t_alt_counts = 2 * (double)count * t_alt_freq;
  }
 
  if(t_is_only_output_non_zero){
    t_one_marker_g1.resize(j);
  }
 //arma::vec timeoutput4 = getTime();
  //return OneMarkerG1;
   //  printTime(timeoutput1, timeoutput2, "Unified_getOneMarker 1");
   //  printTime(timeoutput2, timeoutput3, "Unified_getOneMarker 2");
   //  printTime(timeoutput3, timeoutput4, "Unified_getOneMarker 3");
}

// C++ version of which(). Note: start from 0, not 1 
std::vector<unsigned int> which_cpp(std::vector<std::string> & t_str_vec, 
                                   std::string t_str_value)
{
  std::vector<unsigned int> index_vec;
  for(unsigned int i = 0; i < t_str_vec.size(); i++){
    if(t_str_vec.at(i)==t_str_value)
      index_vec.push_back(i);
  }
  return(index_vec);
}


}

// make a global variable for future usage
// static PLINK::PlinkClass* ptr_gPLINKobj = NULL;

// ptr_gPLINKobj = new PLINK::PlinkClass(t_bimFile,
//                                       t_famFile,
//                                       t_bedFile,
//                                       t_SampleInModel);


// // [[Rcpp::export]]
// void setPLINKobjInR(std::string t_bimFile,
//                     std::string t_famFile,
//                     std::string t_bedFile,
//                     std::vector<std::string> t_SampleInModel)
// {
//   ptr_gPLINKobj = new PLINK::PlinkClass(t_bimFile,
//                                         t_famFile,
//                                         t_bedFile,
//                                         t_SampleInModel);
//   
//   int n = ptr_gPLINKobj->getN();
//   std::cout << "n:\t" << n << std::endl;
// }



