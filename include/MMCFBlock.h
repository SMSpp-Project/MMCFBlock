/*--------------------------------------------------------------------------*/
/*---------------------------- File MMCFBlock.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class MMCFBlock, which implements the
 * Block concept [see Block.h] for a Multicommodity Min Cost Flow problem.
 *
 * \author Francesca Demelas \n
 *         Laboratoire d'Informatique de Paris Nord \n
 *         Universite' Sorbonne Paris Nord \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Enrico Gorgone \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Francesca Demelas, Antonio Frangioni, Enrico Gorgone
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __MMCFBlock
 #define __MMCFBlock  /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Block.h"

#include "MCFBlock.h"

#include "BinaryKnapsackBlock.h"

#include "ColVariable.h"

#include "FRowConstraint.h"

#include "Configuration.h"

#include "Objective.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "ColVariableSolution.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*----------------------- MMCFBlock-RELATED TYPES --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *
 * "Import" basic types from MCFBlock.
 *
 *  @{ */

 using CNumber = MCFBlock::CNumber;
 using c_RHSValue = RowConstraint::c_RHSValue;
 using Vec_CNumber = MCFBlock::Vec_CNumber;
 using FNumber = MCFBlock::FNumber;
 using Vec_FNumber = MCFBlock::Vec_FNumber;

 using FMultiVector = std::vector< Vec_FNumber >;
 using CMultiVector = std::vector< Vec_CNumber >;
 using MultiSubset = std::vector< Block::Subset >;

 using Vec_Bool = std::vector< bool >;

/** @}  end( types ) */
/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup MMCFBlock_CLASSES Classes in MMCFBlock.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS MMCFBlock -------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a linear Multicommodity Min-Cost Flow problem
/** The MMCFBlock represents the linear Multicommodity Min-Cost Flow (MMCF)
 * problem on a directed graph \f$ G = ( N , A ) \f$ with node-arc
 * incidence matrix E and a set K of commodities, each with its costs
 * \f$ c^k \f$, its individual capacities \f$ u^k \f$ and its deficits
 * \f$ b^k \f$, the arcs having the mutual capacities \f$ u \f$:
 *
 * \f[
 *  \min \Big\{ \, \sum_{k \in K} c^k x^k \;:\; E x^k = b^k \;,\;
 *    0 \leq x^k \leq u^k \;\; k \in K \;,\;
 *    \sum_{k \in K} x^k_{ij} \leq u_{ij} \;\; ( i , j ) \in A \, \Big\}
 *  \;.
 * \f]
 *
 * The problem has two natural block structures, between which one chooses
 * by set_structure() or by the Configuration of
 * generate_abstract_variables() (by default the first):
 *
 * - the flow structure, with one MCFBlock per commodity, holding
 *   \f$ E x^k = b^k \f$ and \f$ 0 \leq x^k \leq u^k \f$, while the
 *   MMCFBlock holds the mutual capacity constraints, the only ones that
 *   link the commodities; relaxing them in a Lagrangian way gives the flow
 *   relaxation, separable into |K| Min-Cost Flow problems;
 *
 * - the knapsack structure, with one BinaryKnapsackBlock per arc
 *   \f$ ( i , j ) \f$, whose variables are the scaled flows
 *   \f$ z^k_{ij} = x^k_{ij} / u^k_{ij} \in [ 0 , 1 ] \f$ (with costs
 *   \f$ c^k_{ij} u^k_{ij} \f$) under the continuous knapsack constraint
 *   \f$ \sum_{k \in K} u^k_{ij} z^k_{ij} \leq u_{ij} \f$, while the
 *   MMCFBlock holds the flow conservation constraints, rows of
 *   \f$ E x^k = b^k \f$ written in the \f$ z \f$; relaxing them gives the
 *   knapsack relaxation, separable into |A| continuous knapsack problems.
 *
 * If the arcs have fixed costs \f$ f_{ij} \f$, each knapsack also has the
 * binary design variable \f$ y_{ij} \f$ of cost \f$ f_{ij} \f$, the
 * capacity constraint becoming \f$ \sum_k u^k_{ij} z^k_{ij} \leq u_{ij}
 * y_{ij} \f$, and the strong forcing constraints \f$ z^k_{ij} \leq y_{ij}
 * \f$ can be added [see generate_abstract_constraints()]; the flow
 * structure gets design variables from a father Block [see
 * set_design_variables() and MMCFNetworkDesignBlock]. Both relaxations, and
 * the forcing constraints that make them differ in strength for the
 * network design problem, are those of Crainic, Frangioni and Gendron
 * (2001), Discrete Applied Mathematics 112, 73-99. */

class MMCFBlock : public Block
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 enum MCFType { kMCF , kSPT };

/*--------------------------------------------------------------------------*/
/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/
/*---------------------------- CONSTRUCTOR ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 /// constructor of MMCFBlock
 /** Constructor of MMCFBlock. It accepts a pointer to the father
  * Block, which can be of any type. */

 MMCFBlock( Block *father = nullptr ) : Block( father ) , AR( 0 ) { }

/*--------------------------------------------------------------------------*/
 /// destructor of MMCFBlock

 virtual ~MMCFBlock() { guts_of_destructor(); }

/*@} -----------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// loads the instance from the given file in the given format
 /** Loads a MMCF instance using filename as the "base filename". This method
  * supports several formats depending on \p frmt, that is case-insensitive.
  * In particular, for two single-file formats
  *
  * - frmt == 0 (default) or frmt == 'c': PPRN format
  *
  * - frmt == 's': Canad format
  *
  * it behaves just as the Block method (just open an ifstream and
  * dispatch it load( std::istream & ). However, it also supports 5
  * multi-file formats:
  *
  * - 'm': Mnetgen format
  * - 'p': Jones-Lustig PSP (product-specific problem) format
  * - 'o': Jones-Lustig OSP (origin-specific problem) format
  * - 'd': Jones-Lustig OSP (origin-destination problem) format
  * - 'u': same as 'd' but supply information is looked at in file
  *        input + ".od" rather than input + ".sup" as in all the
  *        other cases
  *
  * where input (prefixed as set by set_filename_prefix(), if any) is
  * completed by the appropriate suffixes ".nod", ".arc", ".mut", ".sup"
  * or ".od" to load different parts of the description of the MMCF
  * instance.
  *
  * TODO: properly document all the formats.
  *
  * If there is any Solver attached to this MMCFBlock then a NBModification
  * (the "nuclear option") is issued. */

 void load( const std::string & input , char frmt = 0 ) override;

/*--------------------------------------------------------------------------*/
 /// load the MMCFBlock out of an istream
 /** Load the MMCFBlock out of an istream. Handles the two single-file
  * formats, i.e., Canad and PPRN.
  *
  * TODO: properly document the formats.
  *
  * If there is any Solver attached to this MMCFBlock then a NBModification
  * (the "nuclear option") is issued. */

 void load( std::istream & input , char frmt = 0 ) override;

/*--------------------------------------------------------------------------*/
 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
  * a MMCFBlock.  */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 /// simplifies the problem
 /** Performs various pre-processing of the data, trying to make the instance
  * more easily solvable. The parameters to be given are the following:
  *
  * IncUk , DecUk   => (>= 0) upper bounds on the increase and decrease of the
  *                    mutual capacities: may be Inf< FNumber >() if unknown;
  *
  * IncUjk , DecUjk => (>= 0) same as above for single-commodity capacities;
  *
  * ChgDfct         => (>= 0) upper bound on the maximum change, in absolute
  *                    value, of the node deficits: it must be a finite
  *                    number, since it is used to generate "loose" but
  *                    finite individual capacities for arcs that have none;
  *
  * DecCsts         => (>= 0) upper bound on the decrease of arc Costs: must
  *                    be < Inf< CNumber >().
  *
  * Giving tight bounds (0 is the best, obviously) may cause the preprocessor
  * to find more redundant coupling constraints, to squeeze down individual
  * arc capacities, to remove more unused arcs and in general to do a better
  * preprocessing; for instance, IncUjk == 0 allows PreProcess() to declare
  * un-existent (set the cost to Inf< CNumber >()) any arc with 0 individual
  * capacity.
  *
  * For all k such that, after the pre-processing, the graph has only a source
  * and no (existing) arcs have a "real" capacity, the type of the subproblem
  * is set to kSPT: all other problem types are left unchanged.
  *
  * Important note: in order for PreProcess() to work, it has to be able to
  * guess at least an upper bound on the maximum quantity of each commodity
  * in the graph. In order to do that, *all arcs* with potentially *negative
  * costs* (ChgCsts is used to estimate that) must have a *finite capacity*.
  *
  * PreProcess() will also look for redundancy in the data structures (e.g.
  * identical costs/deficits/individual capacities for some commodities) and
  * eliminate them, thus possibly saving some memory.
  *
  * It can be called *only once*. The ideal would be that it is automatically
  * called after load(), deserialize() ecc. but this would not allow to set
  * the proper parameters, therefore it has to be done independently (if
  * ever). */

 void PreProcess( FNumber IncUk = 0 , FNumber DecUk = 0 ,
		  FNumber IncUjk = 0 , FNumber DecUjk = 0 ,
		  FNumber ChgDfct = 0 , CNumber DecCsts = 0 );

/*--------------------------------------------------------------------------*/
 /// generate the "abstract representation" of the Variable of the Block
 /** This method generates the "abstract representation" of the Variable of
  * the MMCFBlock, and in fact it decides which formulation of the MMCF
  * problem is implemented. This is controlled by the parameter stvv. If stvv
  * is not nullptr and it is a SimpleConfiguration< int >, or if
  * f_BlockConfig->f_static_variables_Configuration is not nullptr and it is a
  * SimpleConfiguration< int >, then the f_value (an int) dictates which
  * MMCF formulation as follows:
  *
  * - [1]: the standard knapsack formulation in which get_NArcs()
  *   BinaryKnapsackBlock sub-Block are constructed, one for each arc, and
  *   the flow conservation constraints are handled in the father MMCFBlock;
  *
  * - [0]: the standard flow formulation in which get_NComm() MCFBlock
  *   sub-Block are constructed, one for each commodity, and the
  *   linking constraints are handled in the father MMCFBlock;
  *
  * - any value larger than 1 is taken as 1, a negative one as 0.
  *
  * Without any Configuration the flow formulation is used [see the class
  * comment for both models]. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// sets the structure of the MMCFBlock, i.e., which sub-Block it has
 /** Sets the structure of the MMCFBlock [see Block::set_structure()], i.e.,
  * which sub-Block it is made of, which for a MMCF problem is the very choice
  * between the two formulations:
  *
  * - a SimpleConfiguration< int > with value 0: the flow formulation, in
  *   which get_NComm() MCFBlock are constructed, one per commodity, and the
  *   linking constraints are handled in the father MMCFBlock;
  *
  * - a SimpleConfiguration< int > with value 1: the knapsack formulation, in
  *   which get_NArcs() BinaryKnapsackBlock are constructed, one per arc, and
  *   the flow constraints are handled in the father MMCFBlock;
  *
  * - a SimpleConfiguration< int > with value 2: the flow formulation, with
  *   each MCFBlock having the restricted formulation [see
  *   MCFBlock::set_restricted()], i.e., a Variable only for the arcs that
  *   some of its solutions have used, the others being latent [see
  *   get_latent_coefficients()].
  *
  * A MMCF instance has no sub-Block of its own, the tree being entirely a
  * modelling choice, which is why this is the right place for it rather than
  * generate_abstract_variables(); the latter keeps making the choice, out of
  * the Configuration of the Variable, if nobody has made it before, so that
  * everything that used to work still does.
  *
  * The structure can be changed as long as no abstract representation has
  * been generated, in which case the sub-Block are destroyed and rebuilt;
  * afterwards exception is thrown, since rebuilding the tree under a
  * generated abstract representation is not supported. */

 void set_structure( Configuration * strc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the knapsack structure if \p knap, the flow one otherwise
 /** The same as set_structure() with a SimpleConfiguration< int > of value
  * 1 (\p knap == true) or 0, for a Block that has the MMCFBlock as a
  * sub-Block and whose own formulation implies the structure of the latter
  * [see MMCFNetworkDesignBlock]. */

 void set_knapsack_structure( bool knap ) {
  guts_of_set_structure( knap ? KnapsackRelaxation : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// generate the "abstract representation" of the constraints of the Block
 /** Generates the constraints that the MMCFBlock holds in the chosen
  * structure [see the class comment]: the mutual capacity constraints
  * \f$ \sum_k x^k_{ij} \leq u_{ij} \f$ (\f$ \leq \bar{u}_{ij} y_{ij} \f$
  * with design variables, \f$ \bar{u}_{ij} \f$ being
  * get_design_capacity()) in the flow structure, the flow conservation
  * constraints in the knapsack one. If \p stcc, or else the
  * f_static_constraints_Configuration of the BlockConfig, is a
  * SimpleConfiguration< int > of value 1 (default 0), the strong forcing
  * constraints are also generated wherever there are design variables:
  * \f$ x^k_{ij} \leq \bar{u}^k_{ij} y_{ij} \f$ for the arcs of finite cost
  * in the flow structure (\f$ \bar{u}^k_{ij} \f$ being
  * get_design_capacity( k , j )), \f$ z^k_{ij} \leq y_{ij} \f$ in the
  * knapsack one. They do not change the integer problem but tighten its
  * continuous relaxation, at the cost of \f$ |K| |A| \f$ rows. */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override;

/*--------------------------------------------------------------------------*/
 /// generate the Objective of the MMCFBlock
 /** The Objective is all in the sub-Block, whose generate_objective() is
  * called; the MMCFBlock has an FRealObjective of its own nonetheless, whose
  * LinearFunction has no Variable, so that it has an Objective of the same
  * type as any other Block, which is what, e.g., a LagBFunction whose Block
  * is the MMCFBlock needs. */

 void generate_objective( Configuration * objc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// the latent coefficients of a mutual capacity constraint
 /** With the flow structure, a commodity whose MCFBlock has the restricted
  * formulation [see MCFBlock::is_restricted()] has a latent entity for each
  * closed arc, and the mutual capacity constraint \p cnst of arc j has on
  * it, if j is closed in \p sub, the coefficient 1 of the flow Variable it
  * would have; any other Constraint or sub-Block has none. When the arcs
  * that the MCFBlock has opened while it was the son of another Block come
  * back with it, their Variable are added to the mutual capacity
  * constraints of their arcs [see MCFBlock::set_on_home()]. */

 void get_latent_coefficients( const Constraint * cnst , const Block * sub ,
          std::vector< std::pair< Index , double > > & coeffs ) const
  override;

/*--------------------------------------------------------------------------*/
 /// returns a Solution of the MMCFBlock
 /** Returns a ColVariableSolution, which saves the values of the Variable
  * of the MMCFBlock and of those of its sub-Block (one BinaryKnapsackBlock
  * per arc, or one MCFBlock per commodity) through their abstract
  * representation, which is enough to reconstruct the flows and the design;
  * it holds the current values unless \p emptys is true. \p solc is
  * ignored. This is what, e.g., a LagBFunction whose Block is the
  * MMCFBlock keeps in its global pool. */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/** @} ---------------------------------------------------------------------*/
/*--------------- METHODS FOR PRINTING & SAVING THE MMCFBlock --------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for printing & saving the MMCFBlock
 *  @{ */

 /// print the MMCFBlock on an ostream with the given verbosity
 /** Print the MMCFBlock on an ostream. So far vlvl is ignored and only very
  * basic information is printed.
  *
  * TODO: implement some verbosity level that produce output files in at
  *       least some of the single-file formats supported by load(); note
  *       that for multi-file formats, print( std::string & ) must be used.
  */

 void print( std::ostream & output , char vlvl = 0 ) const override;

/*--------------------------------------------------------------------------*/
/// extends Block::serialize( netCDF::NcGroup )
/** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
 * MMCFBlock. See MMCFBlock::deserialize(netCDF::NcGroup) for details of the
 * format of the created netCDF group. */

 void serialize( netCDF::NcGroup & file ) const override;

/** @} ---------------------------------------------------------------------*/
/*-------------- Methods for reading the data of the MCFBlock --------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for reading the data of the MMCFBlock
 *  @{ */

 /// get the number of nodes

 Index get_NNodes( void ) const { return( NNodes ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of arcs

 Index get_NArcs( void ) const { return( NArcs ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get the number of commodities

 Index get_NComm( void ) const { return( NComm ); }

/*--------------------------------------------------------------------------*/
 /// returns the demand of commodity k, i.e., the sum of its positive deficits

 FNumber get_demand( Index k ) const {
  FNumber dem = 0;
  if( k < B.size() )
   for( auto b : B[ k ] )
    if( b > 0 )
     dem += b;
  return( dem );
  }

/*--------------------------------------------------------------------------*/

 bool useFlowRelaxation( void ) const {
  return( ! ( AR & KnapsackRelaxation ) );
 }

/*--------------------------------------------------------------------------*/
 /// getting the current sense of the Objective, which is minimization

 int get_objective_sense( void ) const override final {
  return( f_sense );
  }
  
  /*------------------------------------------------------------------------*/


 /// get the flow of a given arc for a given commodity 
 /** Given a commodity index k and an arc index ij, this function provides
  * the value of the associated variable x^k_ij. In the case of the knapsack
  * relaxation, the variables of the block are rescaled in such a way that
  * \f$ x \in [ 0 , 1 ] \f$. In this case the functions get_flow provide the
  * values already rescaled, i.e., \f$ u^k_{ij} x^k_{ij} \in [ 0 , u^k_{ij}
  * ] \f$. */

 double get_flow( Index k , Index i ) const {
  if( ! ( AR & HasVar ) )
   return( 0 );
 
  if( ! ( AR & KnapsackRelaxation ) )
   return( static_cast< MCFBlock * >( v_Block[ k ] )->get_x( i ) );
  else {
   auto xk = static_cast< BinaryKnapsackBlock * >( v_Block[ i ] )->get_x( k );
   return( k == NComm ? xk : U[ k ][ i ] * xk );
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/ 
 /// get the value of all flow variables associated to a given commodity

 void get_flow( std::vector< double > & fk , Index k ) const {
  if( ! ( AR & HasVar ) ) {
   std::fill( fk.begin(), fk.end() , 0 );
   return;
   }

  if( ! ( AR & KnapsackRelaxation ) )
   static_cast< MCFBlock * >( v_Block[ k ] )->get_x( fk.begin() ,
						   Range( 0 , NArcs ) );
  else
   if( k == NComm )
    for( Index i = 0 ; i < NArcs ; ++i )
     fk[ i ] = static_cast< BinaryKnapsackBlock * >(
						  v_Block[ i ] )->get_x( k );
   else
    for( Index i = 0 ; i < NArcs ; ++i )
     fk[ i ] = U[ k ][ i ] * static_cast< BinaryKnapsackBlock * >(
						  v_Block[ i ] )->get_x( k );
  }

/* - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a pointer to the ColVariable corresponding to the flow k , i

 ColVariable * get_flow_variable( Index k , Index i ) const {
  if( ! ( AR & HasVar ) )
   return( nullptr );

  if( ! ( AR & KnapsackRelaxation ) )
   return( static_cast< MCFBlock * >( v_Block[ k ] )->i2p_x( i ) );
  else
   return( static_cast< BinaryKnapsackBlock * >(
				      v_Block[ i ] )->get_Var( k ) );   
  }

/*--------------------------------------------------------------------------*/
 /// get the potential of flow balance constraint for node i for commodity k

 double get_potential( Index k , Index i ) const {
  if( ! ( AR & HasMutual ) )
   return( 0 );

  if( ! ( AR & KnapsackRelaxation ) )
   return( static_cast< MCFBlock * >( v_Block[ k ] )->get_pi( i ) );
  else
   return( FCs[ k ][ i ].get_dual() );
  }

/*--------------------------------------------------------------------------*/
 /// get the dual value of the linking constraint for arc i

 double get_dual( Index i ) const {
  if( ! ( AR & HasMutual ) )
   return( 0 );

  if( ! ( AR & KnapsackRelaxation ) )
   return( MCs[ i ].get_dual() );
  else
   return( static_cast< BinaryKnapsackBlock * >( v_Block[ i ] )->get_dual()
	   );   
  }


/*--------------------------------------------------------------------------*/
 /// get the potential of flow balance constraint for node i for commodity k

 virtual void set_potential( CNumber pi,  Index k , Index i ) {
  if( ( AR & HasMutual ) ) {
   if( ! ( AR & KnapsackRelaxation ) )
    static_cast< MCFBlock * >( v_Block[ k ] )->set_pi( pi, i );
   else
    FCs[ k ][ i ].set_dual(pi);
   }
  } 

/*--------------------------------------------------------------------------*/
 /// get the dual value of the linking constraint for arc i

 virtual void set_dual( CNumber pi, Index i ) {
  if( ( AR & HasMutual ) ) {
   if( ! ( AR & KnapsackRelaxation ) )
    MCs[ i ].set_dual(pi);
   else
    static_cast< BinaryKnapsackBlock * >( v_Block[ i ] )->set_dual(pi);   
   }
  }


/*--------------------------------------------------------------------------*/
 /// the data of the instance, as they have been loaded

 [[nodiscard]] const CMultiVector & get_C( void ) const { return( C ); }

 [[nodiscard]] const FMultiVector & get_U( void ) const { return( U ); }

 [[nodiscard]] const FMultiVector & get_B( void ) const { return( B ); }

 [[nodiscard]] const Vec_FNumber & get_UTot( void ) const { return( UTot ); }

 [[nodiscard]] const Vec_CNumber & get_F( void ) const { return( F ); }

 [[nodiscard]] c_Subset & get_Startn( void ) const { return( Startn ); }

 [[nodiscard]] c_Subset & get_Endn( void ) const { return( Endn ); }

/*--------------------------------------------------------------------------*/
 /// the mutual capacity constraint of an arc, nullptr if it has none
 /** Returns the mutual capacity constraint of arc j of the flow structure,
  * or nullptr if the arc has none (i.e., it is not among the active ones,
  * as for the slack arcs of get_slack_copy()) or if the constraints have not
  * been generated yet. */

 [[nodiscard]] FRowConstraint * get_mutual_constraint( Index j );

/*--------------------------------------------------------------------------*/
 /// the design Variable of the arcs, in the flow structure
 /** Tells the MMCFBlock that arc j can only be used if the Variable
  * ( *DV )[ j ] is (nonzero, i.e.) 1, DV having one Variable per arc. The
  * Variable belong to another Block, typically a MMCFNetworkDesignBlock
  * that has the MMCFBlock as a sub-Block, as DesignNetworkBlock does with
  * DCNetworkBlock. Then, the mutual capacity constraint of arc j is
  * \f[
  *  \sum_{ k } x^k_j - \bar{u}_j y_j \leq 0 \;,
  * \f]
  * \f$ \bar{u}_j \f$ being UTot_j, or the total demand if UTot_j is
  * infinite, and if the strong forcing constraints are asked for [see
  * generate_abstract_constraints()] also
  * \f[
  *  x^k_j - \bar{u}^k_j y_j \leq 0 \;,
  * \f]
  * for each commodity k for which the arc exists, \f$ \bar{u}^k_j \f$
  * being the smallest among the individual capacity u^k_j, \f$ \bar{u}_j
  * \f$ and the demand of k (the group "Forcing"). It must be called before
  * the constraints are generated, and only with the flow structure;
  * nullptr means that there are no design Variable. */

 void set_design_variables( std::vector< ColVariable > * DV );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the coefficient of y_j in the mutual capacity constraint of arc j

 [[nodiscard]] FNumber get_design_capacity( Index j ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the coefficient of y_j in the forcing constraint of arc j for k

 [[nodiscard]] FNumber get_design_capacity( Index k , Index j ) const;

/*--------------------------------------------------------------------------*/
 /// a copy of the instance with slack arcs through a hub node
 /** Returns a new MMCFBlock with the same data, plus a "hub" node z (the
  * n + 1-th) and the 2 n slack arcs v -> z (arc m + v) and z -> v (arc m +
  * n + v) for each node v, with no mutual capacity constraint. Arc v -> z
  * is open only to the commodities k of which v is an origin (a node with
  * positive deficit in the MMCFBlock convention), with capacity the deficit
  * \f$ b^k_v \f$ and cost 0, arc z -> v only to those of which v is a
  * destination, with capacity \f$ -b^k_v \f$ and cost \p scale times the
  * cost of the costliest simple path of k (n - 1 times its largest arc
  * cost); for the other commodities they are closed. Hence, the copy has a
  * feasible flow whatever capacities its other arcs are given, and the
  * slack arcs are only used if the original arcs cannot carry the demand.
  * If k has one origin o, the flow of k on z -> d is the demand of the pair
  * (o, d) that the original arcs do not carry, and if k has one destination
  * d, that on o -> z: the projection on the original arcs is the same as
  * with one slack arc o -> d per pair, which would make the copy have K P
  * more arcs rather than 2 K n, P being the number of pairs. The infinite
  * individual capacities of the original arcs are replaced by the smaller
  * of the demand and UTot_j, which no feasible flow exceeds, so that all
  * the capacities of the copy are finite. The mutual capacity constraints
  * of the copy are those of the original arcs with finite UTot_j (all of
  * them for the Canad instances). The copy has no father, no design
  * Variable and no abstract representation; the caller owns it. */

 [[nodiscard]] MMCFBlock * get_slack_copy( double scale ) const;

/*--------------------------------------------------------------------------*/

 void load_nc4( std::string & filename ) {
  netCDF::NcFile f( filename, netCDF::NcFile::read );

  netCDF::NcGroupAtt gtype = f.getAtt( "SMS++_file_type" );

  int type = 0;
  gtype.getValues( &type );

  netCDF::NcGroup bg = f.getGroup( "Block_0" );

  deserialize( bg );
  
  CmnIntlz();
  }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
 /// change the demands of a contiguous interval of commodities
 /** Changes the demand of the commodities rng.first + h, for all 0 <= h <
  * rng.second - rng.first, to NDem[ h ]: the deficits of the nodes of
  * commodity k are all multiplied by the ratio between its new demand and
  * its current one, i.e., the sum of its positive deficits, so that where
  * the demand of the commodity is supplied and delivered does not change
  * and a single-origin, single-destination commodity (as those of the
  * Canad instances) gets exactly the new demand. The change is propagated
  * to the flow conservation constraints if they are there (knapsack
  * structure, the Modification being issued according to \p issueAMod),
  * and to the deficits of the MCFBlock of the commodity otherwise (flow
  * structure, according to \p issueMod). A commodity with no demand is
  * left alone, since there is nothing to scale. Any rng.second >=
  * get_NComm() means "up until the end", and \p NDem has to be at least
  * as long as what is left of \p rng (std::invalid_argument is thrown if
  * it is shorter). This is the method a DataMapping of a StochasticBlock
  * calls to make the demands uncertain. */

 void chg_demands( MF_dbl_sp NDem , Range rng = INFRange ,
                   ModParam issueMod = eNoBlck ,
                   ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

void chg_fixed_costs( int seed , double lambda )
{
 std::vector< double > Cmean( get_NArcs() );
 
 for( Index i = 0 ; i < get_NArcs() ; ++i ) {
  Cmean[ i ] = 0;
  for( Index k = 0 ; k < get_NComm() ; ++k )
   if( C[ k ][ i ] < Inf< double >() )
    Cmean[ i ] += C[ k ][ i ] * U[ k ][ i ] / get_NComm();
  }
 
 if( F.size() < get_NArcs() )
  F.resize( get_NArcs() );

 for( Index i = 0 ; i < get_NArcs() ; ++i )
  F[ i ] = lambda * Cmean[ i ];
 }


/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Protected methods for inserting and extracting
 *  @{ */


/*--------------------------------------------------------------------------*/
 /** called at the end of any constructor, does some initializations that are
  * common to them all: it is "protected" for allowing derived classes that
  * use the "void" constructor to call it. */

 void CmnIntlz( void );

/* @} ----------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS  ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructs the sub-Block of the given structure
 /** Constructs the sub-Block of the structure encoded by \p knap, which is
  * either KnapsackRelaxation or 0, destroying the ones of the other structure
  * if they are there; it is what both set_structure() and
  * generate_abstract_variables() do the work with. */

 void guts_of_set_structure( unsigned char knap , bool rflow = false );

/*--------------------------------------------------------------------------*/

 unsigned char AR;   ///< bit-wise coded: what abstract is there

 static constexpr unsigned char HasVar = 1;
 ///< first bit of AR == 1 if the formulation has been chosen already

 static constexpr unsigned char HasMutual = 2;
 ///< second bit of AR == 1 if the Mutual Constraints has been constructed

 static constexpr unsigned char KnapsackRelaxation = 4;
 /**< third bit of AR == 1:
  *
  * - [1]: the standard knapsack formulation in which get_NArcs()
  *   BinaryKnapsackBlock sub-Block are constructed, one for each arc, and
  *   the flow conservation constraints are handled in the father MMCFBlock;
  *
  * - [0]: the standard flow formulation in which get_NComm() MCFBlock
  *   sub-Block are constructed, one for each commodity, and the
  *   linking constraints are handled in the father MMCFBlock.
  *
  * In the knapsack structure the variables are the flows divided by the
  * individual capacities \f$ u^k_{ij} \f$, hence in \f$ [ 0 , 1 ] \f$;
  * get_flow() gives them multiplied back. */

 static constexpr unsigned char slc = 8;
 ///< fourth bit of AR == 1: the strong forcing constraints are there
 /**< Set by generate_abstract_constraints() out of its Configuration
  * [see there]. */
 
 Index NXtrV = 0;      ///< Number of "extra" variables
 Index NXtrC = 0;      ///< Number of "extra" constraints

 Subset IdxBeg;        ///< Description of "extra" constraints: start
 Subset CoefIdx;       ///< Description of "extra" constraints: indices
 Vec_CNumber CoefVal;  ///< Description of "extra" constraints: values

 Index NNodes = 0;     ///< Number of nodes
 Index NArcs = 0;      ///< Number of arcs
 Index NComm = 0;      ///< Number of commodities
 Index NCnst = 0;      ///< Number of arcs with mutual capacity constraints

 CMultiVector C;       ///< Matrix of the arc costs
 FMultiVector U;       ///< Matrix of the arc upper capacities
 FMultiVector B;       ///< Matrix of the node deficits
 FMultiVector I;       ///< Matrix of the variables integrality constraints

 Vec_FNumber UTot;     ///< Vector of mutual capacities
 
 Vec_CNumber F;        ///< Vector of fixed costs

 Subset Startn;        ///< Topology of the graph: starting nodes
 Subset Endn;          ///< Topology of the graph: ending nodes

 Index StrtNme;        ///< The "name" of the first node
 Subset NamesK;        /**< The dual multipliers relative to commodity K
			* start with NamesK[ k ] and end with NamesK[ k + 1 ]
			*/
 Subset Active;        /**< Set of the arcs for which a mutual capacity
			* constraint is defined */
 MultiSubset ActiveK;  ///< Like Active for individual capacities
 bool DrctdPrb;        ///< true if the problem is directed
 std::vector< MCFType > PT;  ///< type of flow subproblem

 Vec_Bool CIsCpy;     ///< true for each row of C[] that is a copy of another
 Vec_Bool UIsCpy;     ///< true for each row of U[] that is a copy of another
 Vec_Bool BIsCpy;     ///< true for each row of B[] that is a copy of another

 std::vector< FRowConstraint > MCs;  ///< the static mutual capacity constrs

 /// the design Variable of the arcs [see set_design_variables()]
 std::vector< ColVariable > * v_design = nullptr;

 /// the forcing constraints of the design [see set_design_variables()]
 std::vector< FRowConstraint > DCs;
 boost::multi_array< FRowConstraint , 2 > FCs;  ///< the static flow constrs
 boost::multi_array< FRowConstraint , 2 > SLCs;
 ///< the static strong forcing constrs
 
 int f_sense = Objective::eMin;

 bool f_rflow = false;  ///< true if the MCFBlock are restricted

 /// adds the Variable of the arcs opened in \p mcf to the mutual rows
 void add_opened( MCFBlock * mcf ,
                  std::vector< std::pair< Index , ColVariable * > > && op );

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 void guts_of_destructor( void );

/*--------------------------------------------------------------------------*/
 /// registers the methods that change the data into the method factory
 /** Registers chg_demands() into the method factory, so that a DataMapping
  * can call it by name. */

 static void static_initialization( void ) {
  register_method< MMCFBlock , MF_dbl_sp , Range >(
   "MMCFBlock::chg_demands" , & MMCFBlock::chg_demands );
  }

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 FRealObjective f_obj;  ///< the (empty) Objective of the MMCFBlock

 SMSpp_insert_in_factory_h;  // insert it in the Block factory

/*--------------------------------------------------------------------------*/

 };  // end( class( MMCFBlock ) )

/*--------------------------------------------------------------------------*/

/*@}  end( group( MMCFBlock_CLASSES ) ) ------------------------------------*/
/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* MMCFBlock.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File MMCFBlock.h ------------------------------*/
/*--------------------------------------------------------------------------*/

