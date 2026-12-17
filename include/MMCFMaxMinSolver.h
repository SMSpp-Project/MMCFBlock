/*--------------------------------------------------------------------------*/
/*------------------------ File MMCFMaxMinSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class MMCFMaxMinSolver, a Solver of MMCFBlock that
 * computes the max-min fair (lexicographically max-min) rates of the
 * commodities by a sequence of Linear Programs, moving from one to the next
 * by Modification of the same Block.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MMCFMaxMinSolver
 #define __MMCFMaxMinSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "MMCFBlock.h"

#include "OneVarConstraint.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup MMCFMaxMinSolver_CLASSES Classes in MMCFMaxMinSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS MMCFMaxMinSolver -------------------------*/
/*--------------------------------------------------------------------------*/
/// the max-min fair rates of the commodities of an MMCFBlock
/** The MMCFMaxMinSolver class implements the Solver interface for the
 * max-min fair allocation of an MMCFBlock: each commodity k with demand
 * \f$ D_k > 0 \f$, i.e., each pair of an origin and a destination of a
 * commodity of the MMCFBlock, is given a rate \f$ X_k \in [ 0 , D_k ] \f$
 * (the flow it sends from the former to the latter) so that the vector of
 * the rates, sorted increasingly, is lexicographically maximal among those
 * of the feasible multicommodity flows; this vector is unique. It is
 * computed by the exact algorithm of Danna, Mandal and Singh (2012), "A
 * practical algorithm for balancing the max-min fairness and throughput
 * objectives in traffic engineering", Proceedings of IEEE INFOCOM 2012,
 * 846-854, that solves the sequence of Linear Programs
 *
 * \f[
 *  (P_i) \quad \max \Big\{ \, t \;:\; t \leq X_k \;\; k \in U \;,\;
 *    t_{h(k)} \leq X_k \;\; k \notin U \;,\; X_k \leq D_k \;,\;
 *    X \mbox{ feasible} \, \Big\} \;,
 * \f]
 *
 * U being the commodities whose rate is not yet fixed and \f$ t_{h(k)} \f$
 * the value of the problem at which k has been fixed (frozen); after each
 * \f$ (P_i) \f$, of value \f$ t_i \f$, the commodities of U whose row
 * \f$ t \leq X_k \f$ has a nonzero dual are frozen at \f$ t_i \f$. This
 * test is sufficient for k not to get more than \f$ t_i \f$ in any optimal
 * solution, and at least one row passes it, since the duals of these rows
 * sum to the coefficient 1 of t; the steps in which the rows of the
 * blocking commodities do not all pass it have the same \f$ t_i \f$.
 *
 * With intSearch == 1 each step is preceded by a search for the commodities
 * that get their whole demand: the largest d among the distinct demands
 * such that all the commodities of U can get \f$ \min \{ d , D_k \} \f$ is
 * found by exponential and then binary search, each probe being the
 * feasibility problem with \f$ t \geq d \f$ and the commodities of U with
 * \f$ D_k < d \f$ given \f$ D_k \f$, and the commodities of U with \f$ D_k
 * \leq d \f$ are frozen at \f$ D_k \f$ (the "binary and linear" algorithm
 * of the same paper, whose number of Linear Programs grows with the number
 * of saturated arcs and only logarithmically with that of the
 * commodities).
 *
 * A commodity of the MMCFBlock may have one origin and several
 * destinations, or the converse (and not several of both), each pair
 * having as demand the smaller of the two deficits and as rate its flow in
 * a flow decomposition: without individual capacities on the arcs, the
 * pairs that share the origin give the same rates whether they are one
 * commodity or one each, and the former has as many flow variables per arc
 * as there are origins rather than pairs.
 *
 * All the Linear Programs are the same Block, built once out of the
 * MMCFBlock and owned by the MMCFMaxMinSolver: an AbstractBlock R with no
 * Variable and no Objective of its own, whose sub-Block are an AbstractBlock
 * T and the copy S of the MMCFBlock with slack arcs through a hub node z
 * [see MMCFBlock::get_slack_copy()], whose costs are all zero. The slack
 * arc of a pair k of an origin o and a destination d is z -> d if its
 * commodity has one origin and o -> z otherwise, its flow \f$ s_k \f$
 * being the demand that k does not send, so that \f$ X_k = D_k - s_k \f$.
 * T has the variable t, its bounds \f$ d \leq t \leq \max_k D_k \f$
 * (group "Bound"; d is 0 save in the probes) and the Objective \f$ \min -t
 * \f$; R has the rows \f$ s_k + t \leq D_k \f$ (group "Rate"), which link
 * T and S. Freezing k at \f$ r \f$ makes the right-hand side of its row
 * \f$ D_k + \max_h D_h \f$, so that it constrains nothing but stays a
 * \f$ \leq \f$ row (a Lagrangian Solver supports no other change), and
 * the capacity of its slack arc \f$ D_k - r \f$, i.e., two changes of
 * bounds, which an inner Solver that re-optimizes applies to the
 * problem it has, starting from its previous solution, which stays
 * feasible.
 *
 * The inner Solver, registered to R, is the first Solver in the factory of
 * the BlockSolverConfig whose filename is the string parameter strInnerBSC,
 * with its ComputeConfig: any CDASolver giving the dual values of the rows,
 * e.g., a :MILPSolver, or a LagrangianDualSolver, which relaxes the rows
 * "Rate" and, with intRecursive, the mutual capacity constraints of S, so
 * that its components are T and the MCFBlock of S; this is possible because
 * R has the shape it requires. The value of \f$ (P_i) \f$ is the lower
 * bound of the inner Solver [see Solver::get_lb()], hence, with a Lagrangian
 * Solver, the rates are exact up to its accuracy, and dblFreezeTol has to
 * be larger than the error of its multipliers. R is built, and the inner
 * Solver attached to it, by the first compute() after the Block or the
 * BlockSolverConfig is set and after any Modification of the MMCFBlock.
 * Unless intScratch is set, the same inner Solver solves all the Linear
 * Programs, each one starting from the solution of the previous one.
 *
 * The parameters, besides intLogVerb (one line per Linear Program on the
 * log if positive, and one per frozen commodity if larger than 1), are
 *
 * - intSearch [0]: 0 for the linear algorithm, 1 for the binary and linear
 *   one;
 *
 * - intScratch [0]: if 1, each Linear Program is solved by an inner Solver
 *   that has solved none before, made out of the BlockSolverConfig as the
 *   first one and registered to R in place of the previous one, so that it
 *   loads R as it is and starts with nothing of the previous solves (e.g.,
 *   with no basis); the Linear Programs, hence the rates, are the same, and
 *   only the work of the inner Solver changes (this is the reference
 *   against which re-optimization is measured);
 *
 * - dblFreezeTol [1e-6]: a commodity is frozen if the absolute value of
 *   the dual of its row is larger than this; if none is, the one of
 *   largest absolute value is;
 *
 * - dblLevelTol [1e-6]: a step whose inner Solver returns kLowPrecision is
 *   used only if the bounds it gives on the optimal value \f$ v \f$ of the
 *   Linear Program, \f$ \underline{v} \leq v \leq \bar{v} \f$ (get_lb()
 *   and get_ub()), are both finite and
 *   \f$ \bar{v} - \underline{v} \leq \varepsilon \max\{ 1 ,
 *   |\underline{v}| \} \f$, with \f$ \varepsilon \f$ this; otherwise
 *   compute() fails;
 *
 * - strInnerBSC [""]: the filename of the BlockSolverConfig of the inner
 *   Solver.
 *
 * After compute() the rates are given by get_rates(), the value of each
 * linear step by get_levels(), the number of Linear Programs solved by
 * get_num_LP(), the iterations of the inner Solver by
 * get_elapsed_iterations(), and get_var_solution() writes the flows of the
 * last feasible Linear Program, which are max-min fair, into the Variable
 * of the MMCFBlock (if it has them). */

class MMCFMaxMinSolver : public Solver
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/

 using Vec_double = std::vector< double >;  ///< a vector of double

 /// public enum for the int parameters of MMCFMaxMinSolver
 enum int_par_type_MMS {
  intSearch = intLastAlgPar ,  ///< 0 linear, 1 binary and linear
  intScratch ,                 ///< a new inner Solver for each LP
  intLastMMSPar  ///< first allowed int parameter for derived classes
  };

 /// public enum for the double parameters of MMCFMaxMinSolver
 enum dbl_par_type_MMS {
  dblFreezeTol = dblLastAlgPar ,  ///< threshold on the dual of a row
  dblLevelTol ,                   ///< certified gap of a kLowPrecision step
  dblLastMMSPar  ///< first allowed double parameter for derived classes
  };

 /// public enum for the string parameters of MMCFMaxMinSolver
 enum str_par_type_MMS {
  strInnerBSC = strLastAlgPar ,  ///< BlockSolverConfig of the inner one
  strLastMMSPar  ///< first allowed string parameter for derived classes
  };

/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
 /// constructor: no Block, no inner Solver

 MMCFMaxMinSolver( void ) : Solver() {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// destructor: deletes the inner Block, Solver and BlockSolverConfig

 ~MMCFMaxMinSolver() override;

/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
 /// sets the Block, which compute() requires to be an MMCFBlock

 void set_Block( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the int parameters (see the class comment)

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the double parameters (see the class comment)

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the string parameters (see the class comment)
 /** Sets strInnerBSC, reading the BlockSolverConfig out of the file;
  * std::invalid_argument is thrown if it is not one. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// any Modification of the MMCFBlock makes the next compute() rebuild R

 void add_Modification( sp_Mod & mod ) override {
  if( ! f_no_Mod )
   f_stale = true;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the log, which is also that of the inner Solver

 void set_log( std::ostream * log_stream = nullptr ) override {
  Solver::set_log( log_stream );
  if( f_inner )
   f_inner->set_log( log_stream );
  }

/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
 /// computes the max-min fair rates (see the class comment)
 /** Returns kOK if all the commodities have been frozen, kError if the
  * Block is not an MMCFBlock, there is no inner Solver or the inner
  * Solver fails on a Linear Program that has a solution (the linear steps
  * have one, since giving 0 to every commodity of U is feasible); the
  * inner Solver ending a linear step with kLowPrecision is a failure, as
  * its value may be far from the optimal one. */

 int compute( bool changedvars = true ) override;

/*---------------------- METHODS FOR READING RESULTS -----------------------*/
 /// returns the smallest rate, \f$ t_0 \f$ (Inf if there is none)

 [[nodiscard]] OFValue get_var_value( void ) override {
  return( v_level.empty() ? Inf< OFValue >() : v_level.front() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns true if the last compute() has frozen all the commodities

 [[nodiscard]] bool has_var_solution( void ) override {
  return( f_status == kOK );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// writes the max-min fair flows into the Variable of the MMCFBlock

 void get_var_solution( Configuration * solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the max-min fair rate of each pair
 /** The rates of the pairs of an origin and a destination, those of the
  * commodities in their order and, within one, by origin and then by
  * destination. */

 [[nodiscard]] const Vec_double & get_rates( void ) const {
  return( v_rate );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the value \f$ t_i \f$ of each linear step

 [[nodiscard]] const Vec_double & get_levels( void ) const {
  return( v_level );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the number of Linear Programs solved by the last compute()

 [[nodiscard]] Index get_num_LP( void ) const { return( f_nlp ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the iterations of the inner Solver in the last compute()

 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_iter );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// returns the inner Solver (nullptr if there is none)

 [[nodiscard]] Solver * get_inner_Solver( void ) const { return( f_inner ); }

/*----------------- METHODS FOR HANDLING THE PARAMETERS --------------------*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastMMSPar ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastMMSPar ) );
  }

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastMMSPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( ( par == intSearch ) || ( par == intScratch ) )
   return( 0 );
  return( Solver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( ( par == dblFreezeTol ) || ( par == dblLevelTol ) )
   return( 1e-6 );
  return( Solver::get_dflt_dbl_par( par ) );
  }

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  static const std::string empty;
  if( par == strInnerBSC )
   return( empty );
  return( Solver::get_dflt_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intSearch )
   return( f_search );
  if( par == intScratch )
   return( f_scratch );
  if( par == intLogVerb )
   return( f_verb );
  return( Solver::get_int_par( par ) );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblFreezeTol )
   return( f_tol );
  if( par == dblLevelTol )
   return( f_lvl_tol );
  return( Solver::get_dbl_par( par ) );
  }

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == strInnerBSC )
   return( f_bsc_name );
  return( Solver::get_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intSearch" )
   return( intSearch );
  if( name == "intScratch" )
   return( intScratch );
  return( Solver::int_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblFreezeTol" )
   return( dblFreezeTol );
  if( name == "dblLevelTol" )
   return( dblLevelTol );
  return( Solver::dbl_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strInnerBSC" )
   return( strInnerBSC );
  return( Solver::str_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string par = "intSearch";
  static const std::string scr = "intScratch";
  if( idx == intSearch )
   return( par );
  if( idx == intScratch )
   return( scr );
  return( Solver::int_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string par = "dblFreezeTol";
  static const std::string lvl = "dblLevelTol";
  if( idx == dblFreezeTol )
   return( par );
  if( idx == dblLevelTol )
   return( lvl );
  return( Solver::dbl_par_idx2str( idx ) );
  }

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::string par = "strInnerBSC";
  if( idx == strInnerBSC )
   return( par );
  return( Solver::str_par_idx2str( idx ) );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// builds R out of the MMCFBlock and attaches the inner Solver to it
 /** Returns false, leaving nothing built, if there is no MMCFBlock or no
  * BlockSolverConfig or none of its Solver is in the factory;
  * std::invalid_argument is thrown if a commodity has more than one
  * origin and more than one destination. */

 bool build( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// makes a new inner Solver out of the BlockSolverConfig, registered to R

 void new_inner( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// deletes R and the inner Solver, if any

 void drop( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// sets the state of commodity h (an index into the rows)
 /** Sets the right-hand side of the row of h to \p rhs and the capacity of
  * its slack arc to \p cap, issuing a Modification only for what changes. */

 void set_state( Index h , double rhs , double cap );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// solves R, returning the status of the inner Solver
 /** With intScratch, a new inner Solver replaces the previous one if the
  * latter has already solved a Linear Program [see new_inner()]. */

 int solve( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the search phase of intSearch == 1, returning false on failure

 bool search_phase( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the linear step, returning false on failure

 bool linear_step( void );

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 std::string f_bsc_name;           ///< filename of the BlockSolverConfig
 BlockSolverConfig * f_bsc = nullptr;  ///< the inner BlockSolverConfig

 int f_search = 0;                 ///< intSearch
 int f_scratch = 0;                ///< intScratch
 int f_verb = 0;                   ///< intLogVerb
 double f_tol = 1e-6;              ///< dblFreezeTol
 double f_lvl_tol = 1e-6;          ///< dblLevelTol

 AbstractBlock * f_R = nullptr;    ///< the Block of the Linear Programs
 AbstractBlock * f_T = nullptr;    ///< the sub-Block of R with t
 double f_dmax = 0;                ///< the largest demand
 MMCFBlock * f_S = nullptr;        ///< its sub-Block, the slack copy
 Solver * f_inner = nullptr;       ///< the inner Solver, registered to R
 Index f_is = 0;                   ///< its position in the BlockSolverConfig
 bool f_used = false;              ///< true if f_inner has solved an LP
 bool f_stale = true;              ///< true if R has to be built anew

 ColVariable * f_t = nullptr;      ///< the variable t of R
 std::vector< FRowConstraint > * f_rows = nullptr;  ///< the rows of R
 BoxConstraint * f_bound = nullptr;  ///< the bound on t of R
 FRealObjective f_obj;             ///< the Objective of T

 std::vector< Index > v_comm;   ///< the commodity of each row (pair)
 std::vector< Index > v_slack;  ///< the slack arc of each row
 Vec_double v_dem;   ///< the demand of each row
 Vec_double v_rhs;   ///< the current right-hand side of each row
 Vec_double v_cap;   ///< the current capacity of each slack arc
 std::vector< bool > v_free;  ///< true for the rows of U

 Vec_double v_rate;  ///< the rate of each row (pair)
 Vec_double v_level; ///< the value of each linear step
 Vec_double v_dist;  ///< the distinct demands, increasing, 0 first
 Index f_feas = 0;   ///< index in v_dist of the last feasible probe
 Index f_nfree = 0;  ///< number of rows in U

 int f_status = kUnEval;  ///< status of the last compute()
 Index f_nlp = 0;         ///< Linear Programs solved by it
 long f_iter = 0;         ///< iterations of the inner Solver in it
 bool f_has_x = false;    ///< true if a Linear Program had a solution

/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 SMSpp_insert_in_factory_h;  // insert MMCFMaxMinSolver in the factory

/*--------------------------------------------------------------------------*/

 };  // end( class( MMCFMaxMinSolver ) )

/** @} end( group( MMCFMaxMinSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* MMCFMaxMinSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File MMCFMaxMinSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
