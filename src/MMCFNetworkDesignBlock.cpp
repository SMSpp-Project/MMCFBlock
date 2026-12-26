/*--------------------------------------------------------------------------*/
/*--------------------- File MMCFNetworkDesignBlock.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MMCFNetworkDesignBlock class.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "MMCFNetworkDesignBlock.h"

#include "AbstractBlock.h"
#include "BlockSolverConfig.h"
#include "CDASolver.h"
#include "OneVarConstraint.h"

#include <algorithm>
#include <cmath>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_1( MMCFNetworkDesignBlock );

namespace {

/// tells the Block whose groups are \p groups that the container \p c of
/// the last of them is its own, which it then deletes

template< class C >
void own( const Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*----------------------------- METHODS ------------------------------------*/
/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::load( std::istream & input , char frmt )
{
 guts_of_destructor();

 f_mmcf = new MMCFBlock();
 f_mmcf->load( input , frmt );

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::deserialize( const netCDF::NcGroup & group )
{
 auto sg = group.getGroup( "MMCFBlock" );
 if( sg.isNull() )
  throw( std::logic_error( "MMCFNetworkDesignBlock::deserialize: the "
			   "MMCFBlock group is required" ) );

 guts_of_destructor();

 f_mmcf = new MMCFBlock();
 f_mmcf->deserialize( sg );

 if( auto d = group.getDim( "Budget" ) ; ! d.isNull() )
  f_budget = d.getSize();

 Block::deserialize( group );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::serialize( netCDF::NcGroup & group ) const
{
 Block::serialize( group );

 if( f_mmcf ) {
  auto sg = group.addGroup( "MMCFBlock" );
  f_mmcf->serialize( sg );
  }

 if( f_budget < Inf< Index >() )
  group.addDim( "Budget" , f_budget );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::set_budget( Index budget )
{
 if( AR & HasCons )
  throw( std::logic_error( "MMCFNetworkDesignBlock::set_budget: the "
			   "constraints have been generated already" ) );
 f_budget = budget;
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_abstract_variables(
						     Configuration * stvv )
{
 static const std::string _prfx =
                      "MMCFNetworkDesignBlock::generate_abstract_variables: ";

 if( AR & HasVar )
  return;

 if( ! f_mmcf )
  throw( std::logic_error( _prfx + "no instance has been loaded" ) );

 // the formulation, and the scale of the cost of the slack arcs - - - - - - -
 if( ( ! stvv ) && f_BlockConfig )
  stvv = f_BlockConfig->f_static_variables_Configuration;
 if( auto c = dynamic_cast< SimpleConfiguration< int > * >( stvv ) )
  f_form = c->f_value;
 else
  if( auto c = dynamic_cast< SimpleConfiguration< std::pair< int ,
                                                   double > > * >( stvv ) ) {
   f_form = c->f_value.first;
   f_slack_scale = c->f_value.second;
   }
 if( ( f_form != kMonolithic ) && ( f_form != kBenders ) &&
     ( f_form != kSeparable ) && ( f_form != kArc ) )
  throw( std::invalid_argument( _prfx + "unknown formulation " +
				std::to_string( f_form ) ) );

 if( f_form == kSeparable ) {
  generate_separable_variables();
  AR |= HasVar;
  return;
  }

 // the design Variable, but in kArc, where they are in the sub-Block - - -
 if( f_form != kArc ) {
  v_y.resize( f_mmcf->get_NArcs() );
  for( auto & y : v_y )
   y.set_type( ColVariable::kBinary , eNoMod );
  add_static_variable( v_y , "y" );
  }

 if( f_form == kMonolithic ) {
  // the MMCFBlock is the sub-Block, with the flow structure (its default),
  // and the y are its design Variable
  add_nested_Block( f_mmcf );
  f_mmcf->generate_abstract_variables();
  f_mmcf->set_design_variables( & v_y );
  }
 else if( f_form == kArc ) {
  // the MMCFBlock is the sub-Block, with one BinaryKnapsackBlock per arc
  // whose last item is the design Variable of the arc
  add_nested_Block( f_mmcf );
  f_mmcf->set_knapsack_structure( true );
  f_mmcf->generate_abstract_variables();
  }
 else {
  // the epigraph Variable of the cost of the flow, and the hidden copy
  v_epi.set_type( ColVariable::kContinuous , eNoMod );
  add_static_variable( v_epi , "v" );

  f_sub = f_mmcf->get_slack_copy( f_slack_scale );
  f_sub->generate_abstract_variables();
  f_sub->generate_abstract_constraints();
  f_sub->generate_objective();

  // how the copy is solved: the extra Configuration of the BlockConfig
  Configuration * extra = f_BlockConfig ?
                          f_BlockConfig->f_extra_Configuration : nullptr;
  BlockConfig * bc = nullptr;
  BlockSolverConfig * bsc = nullptr;
  if( auto c = dynamic_cast< BlockSolverConfig * >( extra ) )
   bsc = c;
  else
   if( auto c = dynamic_cast< SimpleConfiguration< std::pair<
			 Configuration * , Configuration * > > * >( extra ) ) {
    bc = dynamic_cast< BlockConfig * >( c->f_value.first );
    bsc = dynamic_cast< BlockSolverConfig * >( c->f_value.second );
    if( ( ! bsc ) && c->f_value.second )
     throw( std::invalid_argument( _prfx + "the second element of the "
				   "extra Configuration must be a "
				   "BlockSolverConfig" ) );
    }
   else
    if( extra )
     throw( std::invalid_argument( _prfx + "the extra Configuration must be "
				   "a BlockSolverConfig or a pair of a "
				   "BlockConfig and a BlockSolverConfig" ) );
  if( bc )
   bc->apply( f_sub );
  if( bsc )
   bsc->apply( f_sub );
  }

 AR |= HasVar;
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_abstract_constraints(
						       Configuration * stcc )
{
 if( AR & HasCons )
  return;

 if( ! ( AR & HasVar ) )
  generate_abstract_variables();

 if( f_form == kSeparable ) {
  generate_separable_constraints();
  AR |= HasCons;
  return;
  }

 // the budget constraint, sum_j y_j <= K_A, if there is a budget
 if( f_budget < Inf< Index >() ) {
  const Index m = f_mmcf->get_NArcs();
  LinearFunction::v_coeff_pair coeffs( m );
  for( Index j = 0 ; j < m ; ++j ) {
   auto yj = get_y( j );
   if( ! yj )
    throw( std::logic_error( "MMCFNetworkDesignBlock::"
			     "generate_abstract_constraints: a budget "
			     "with no design Variable" ) );
   coeffs[ j ] = std::make_pair( yj , double( 1 ) );
   }
  f_budget_cnst.set_lhs( -Inf< double >() );
  f_budget_cnst.set_rhs( double( f_budget ) );
  f_budget_cnst.set_function( new LinearFunction( std::move( coeffs ) ,
						  0 ) );
  add_static_constraint( f_budget_cnst , "Budget" );
  }

 if( f_form != kBenders ) {
  // the Configuration of the constraints is the one of the MMCFBlock, e.g.,
  // whether it has the forcing ones [see MMCFBlock::set_design_variables()]
  if( ( ! stcc ) && f_BlockConfig )
   stcc = f_BlockConfig->f_static_constraints_Configuration;
  f_mmcf->generate_abstract_constraints( stcc );
  }
 else {
  add_dynamic_constraint( v_cuts , "Benders" );

  // the cut at y = 1, which bounds v from the start; it is there only if
  // the copy has a Solver, otherwise it comes with the first separation
  if( ! f_sub->get_registered_solvers().empty() ) {
   std::vector< double > y0( v_y.size() );
   for( Index j = 0 ; j < v_y.size() ; ++j ) {
    y0[ j ] = v_y[ j ].get_value();
    v_y[ j ].set_value( 1 );
    }
   separate_Benders_cut( -1 );
   for( Index j = 0 ; j < v_y.size() ; ++j )
    v_y[ j ].set_value( y0[ j ] );
   }
  }

 AR |= HasCons;
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_dynamic_constraints(
						       Configuration * dycc )
{
 if( f_form != kBenders )
  return;

 double eps_rel = 1e-6;
 if( ( ! dycc ) && f_BlockConfig )
  dycc = f_BlockConfig->f_dynamic_constraints_Configuration;
 if( auto c = dynamic_cast< SimpleConfiguration< std::pair< int ,
                                                   double > > * >( dycc ) )
  eps_rel = c->f_value.second;

 separate_Benders_cut( eps_rel );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_objective( Configuration * objc )
{
 if( AR & HasObj )
  return;

 if( ! ( AR & HasVar ) )
  generate_abstract_variables();

 // in kArc the fixed costs are in the BinaryKnapsackBlock, and v_y is empty
 const auto & F = f_mmcf->get_F();
 LinearFunction::v_coeff_pair coeffs;
 for( Index j = 0 ; j < v_y.size() ; ++j )
  if( ( j < F.size() ) && ( F[ j ] != 0 ) )
   coeffs.push_back( std::make_pair( & v_y[ j ] , double( F[ j ] ) ) );
 if( f_form == kBenders )
  coeffs.push_back( std::make_pair( & v_epi , double( 1 ) ) );

 f_obj.set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
 f_obj.set_sense( Objective::eMin , eNoMod );
 set_objective( & f_obj );

 // the costs of the flow are in the MCFBlock, in kMonolithic, all the costs
 // in the sub-Block of the MMCFBlock, in kArc, and in the sub-Block, in
 // kSeparable
 if( ( f_form == kMonolithic ) || ( f_form == kArc ) )
  f_mmcf->generate_objective();
 if( f_form == kSeparable )
  generate_separable_objectives();

 AR |= HasObj;
 }

/*--------------------------------------------------------------------------*/

ColVariable * MMCFNetworkDesignBlock::get_y( Index j )
{
 if( f_form != kArc )
  return( & ( *p_y )[ j ] );

 if( ! ( AR & HasVar ) )
  return( nullptr );

 // the item after the flows of the commodities, if the fixed costs gave it
 const Index nc = f_mmcf->get_NComm();
 auto bk = static_cast< BinaryKnapsackBlock * >(
					       f_mmcf->get_nested_Block( j ) );
 if( ( ! bk ) || ( bk->get_NItems() <= nc ) )
  return( nullptr );
 return( bk->get_Var( nc ) );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::set_subproblem_capacities(
					      const std::vector< double > & y )
{
 const Index m = v_y.size();
 const auto & UTot = f_sub->get_UTot();
 const auto & U = f_sub->get_U();

 // the arcs whose y is not the one the copy has been given last
 Subset chg;
 for( Index j = 0 ; j < m ; ++j )
  if( ( j >= v_ylast.size() ) || ( v_ylast[ j ] != y[ j ] ) )
   chg.push_back( j );
 if( chg.empty() )
  return;

 // the mutual capacities, those of the arcs that have one
 for( auto j : chg )
  if( auto mc = f_sub->get_mutual_constraint( j ) )
   mc->set_rhs( UTot[ j ] * y[ j ] );

 // the individual capacities of each commodity, i.e., of its MCFBlock
 for( Index k = 0 ; k < f_sub->get_NComm() ; ++k ) {
  auto mk = static_cast< MCFBlock * >( f_sub->get_nested_Block( k ) );
  Subset nms;
  MCFBlock::Vec_FNumber nu;
  for( auto j : chg )
   if( ! mk->is_closed( j ) ) {
    nms.push_back( j );
    nu.push_back( U[ k ][ j ] * y[ j ] );
    }
  if( ! nms.empty() )
   mk->chg_ucaps( MF_dbl_sp( nu ) , std::move( nms ) , true );
  }

 v_ylast = y;
 }

/*--------------------------------------------------------------------------*/

bool MMCFNetworkDesignBlock::separate_Benders_cut( double eps_rel )
{
 if( ( f_form != kBenders ) || ( ! f_sub ) ||
     f_sub->get_registered_solvers().empty() )
  return( false );

 // the current y; an integer one that is integer up to the tolerance of
 // the Solver (say, 1 - 4e-8 at an integer solution of a MILP) is rounded,
 // since its tiny fraction would otherwise become a tiny capacity of the
 // copy (the cut is valid whatever y it is computed at)
 const Index m = v_y.size();
 std::vector< double > y( m );
 for( Index j = 0 ; j < m ; ++j ) {
  y[ j ] = std::clamp( v_y[ j ].get_value() , 0.0 , 1.0 );
  if( v_y[ j ].is_integer() &&
      ( std::abs( y[ j ] - std::round( y[ j ] ) ) <= IntTol ) )
   y[ j ] = std::round( y[ j ] );
  }

 set_subproblem_capacities( y );

 // solve the copy at the current y- - - - - - - - - - - - - - - - - - - - -
 auto slvr = dynamic_cast< CDASolver * >(
                                    f_sub->get_registered_solvers().front() );
 if( ! slvr )
  return( false );
 const int st = slvr->compute();
 if( ( st != Solver::kOK ) && ( st != Solver::kLowPrecision ) )
  return( false );
 // the cut is read off the dual solution, which a Solver may not have
 // (e.g., one that has solved the copy as a MIP)
 if( ! slvr->has_dual_solution() )
  return( false );
 f_slv_val = slvr->get_var_value();
 slvr->get_dual_solution();

 // the multipliers of the mutual capacities, and the arcs that have one - -
 /* The sign with which the Solver writes them is not relevant: any lambda
  * >= 0 gives a valid cut, and of the two the one of the larger value at y
  * is taken, which is the one of the Solver. */
 const auto & UTot = f_sub->get_UTot();
 const auto & U = f_sub->get_U();
 std::vector< double > dual( m , 0 );
 std::vector< bool > hasmc( m , false );
 for( Index j = 0 ; j < m ; ++j )
  if( auto mc = f_sub->get_mutual_constraint( j ) ) {
   dual[ j ] = mc->get_dual();
   hasmc[ j ] = true;
   }

 // the cut of a given lambda: alpha + g' y, by weak duality - - - - - - - -
 auto cut = [ & ]( double sgn , double & alpha , std::vector< double > & g ) {
  alpha = 0;
  g.assign( m , 0 );
  for( Index j = 0 ; j < m ; ++j )
   if( hasmc[ j ] )
    g[ j ] = - std::max( 0.0 , sgn * dual[ j ] ) * UTot[ j ];

  for( Index k = 0 ; k < f_sub->get_NComm() ; ++k ) {
   auto mk = static_cast< MCFBlock * >( f_sub->get_nested_Block( k ) );
   const Index n = mk->get_NNodes();
   MCFBlock::Vec_CNumber pi( n );
   mk->get_pi( pi.begin() , Block::Range( 0 , n ) );

   // b' pi, the flow conservation constraints
   const auto & B = mk->get_B();
   for( Index i = 0 ; i < std::min( n , Index( B.size() ) ) ; ++i )
    alpha += B[ i ] * pi[ i ];

   // and the capacities, mu = min( 0 , reduced cost ) of each open arc
   for( Index j = 0 ; j < mk->get_NArcs() ; ++j ) {
    if( mk->is_closed( j ) || mk->is_deleted( j ) )
     continue;
    double rc = mk->get_C( j ) + pi[ mk->get_SN( j ) - 1 ]
                               - pi[ mk->get_EN( j ) - 1 ];
    if( ( j < m ) && hasmc[ j ] )
     rc += std::max( 0.0 , sgn * dual[ j ] );
    const double mu = std::min( 0.0 , rc );
    if( mu == 0 )
     continue;
    if( j < m )   // the capacity of the arc is U y
     g[ j ] += mu * U[ k ][ j ];
    else          // a slack arc, whose capacity is fixed
     alpha += mu * mk->get_U( j );
    }
   }
  };

 double alpha , alpha2;
 std::vector< double > g , g2;
 cut( 1 , alpha , g );
 cut( -1 , alpha2 , g2 );
 auto value = [ & ]( double a , const std::vector< double > & gg ) {
  double v = a;
  for( Index j = 0 ; j < m ; ++j )
   v += gg[ j ] * y[ j ];
  return( v );
  };
 if( value( alpha2 , g2 ) > value( alpha , g ) ) {
  alpha = alpha2;
  g.swap( g2 );
  }
 f_cut_val = value( alpha , g );

 // add it if it is violated enough- - - - - - - - - - - - - - - - - - - - -
 if( eps_rel >= 0 ) {
  const double v = v_epi.get_value();
  if( f_cut_val - v <= eps_rel * std::max( std::abs( v ) , 1.0 ) )
   return( false );
  }

 // v - g' y >= alpha
 LinearFunction::v_coeff_pair coeffs;
 coeffs.reserve( m + 1 );
 coeffs.push_back( std::make_pair( & v_epi , double( 1 ) ) );
 for( Index j = 0 ; j < m ; ++j )
  if( g[ j ] != 0 )
   coeffs.push_back( std::make_pair( & v_y[ j ] , - g[ j ] ) );

 std::list< FRowConstraint > lst( 1 );
 lst.back().set_lhs( alpha );
 lst.back().set_rhs( Inf< RowConstraint::RHSValue >() );
 lst.back().set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
 add_dynamic_constraints( v_cuts , lst , eNoBlck );
 return( true );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_separable_variables( void )
{
 // an AbstractBlock deletes only the containers it is told how to dispose
 // of [see BaseGroup::set_storage_deleter()]: those of the sub-Block are
 // made here, and each sub-Block is told to delete its own
 const Index m = f_mmcf->get_NArcs();
 const auto & C = f_mmcf->get_C();

 // one AbstractBlock per arc j, with the x^k_j of the commodities k that
 // can use it and z_j
 v_x.assign( m , nullptr );
 v_z.assign( m , nullptr );
 v_comm.assign( m , {} );
 for( Index j = 0 ; j < m ; ++j ) {
  auto ab = new AbstractBlock( this );
  for( Index k = 0 ; k < f_mmcf->get_NComm() ; ++k )
   if( C[ k ][ j ] < Inf< MCFBlock::CNumber >() )
    v_comm[ j ].push_back( k );

  auto x = new std::vector< ColVariable >( v_comm[ j ].size() );
  for( auto & xk : *x )
   xk.set_type( ColVariable::kNonNegative , eNoMod );
  ab->add_static_variable( *x , "x" );
  own( ab->get_static_variable_groups() , x );

  auto z = new std::vector< ColVariable >( 1 );
  z->front().set_type( ColVariable::kBinary , eNoMod );
  ab->add_static_variable( *z , "z" );
  own( ab->get_static_variable_groups() , z );

  v_x[ j ] = x;
  v_z[ j ] = & z->front();
  add_nested_Block( ab );
  }

 // and the last one with the y
 auto yb = new AbstractBlock( this );
 auto y = new std::vector< ColVariable >( m );
 for( auto & yj : *y )
  yj.set_type( ColVariable::kBinary , eNoMod );
 yb->add_static_variable( *y , "y" );
 own( yb->get_static_variable_groups() , y );
 p_y = y;
 add_nested_Block( yb );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_separable_constraints( void )
{
 // the containers of the sub-Block are theirs, as in
 // generate_separable_variables()
 const Index m = f_mmcf->get_NArcs();
 const Index n = f_mmcf->get_NNodes();
 const Index nc = f_mmcf->get_NComm();
 const auto & Startn = f_mmcf->get_Startn();
 const auto & Endn = f_mmcf->get_Endn();
 const auto & B = f_mmcf->get_B();

 // those of the arcs: sum_k x^k_j <= ubar_j z_j, x^k_j <= ubar^k_j z_j
 for( Index j = 0 ; j < m ; ++j ) {
  auto ab = static_cast< AbstractBlock * >( v_Block[ j ] );
  auto & x = *v_x[ j ];

  auto mut = new std::vector< FRowConstraint >( 1 );
  LinearFunction::v_coeff_pair coeffs( x.size() + 1 );
  for( Index t = 0 ; t < x.size() ; ++t )
   coeffs[ t ] = std::make_pair( & x[ t ] , double( 1 ) );
  coeffs.back() = std::make_pair( v_z[ j ] ,
			  - double( f_mmcf->get_design_capacity( j ) ) );
  mut->front().set_lhs( -Inf< double >() );
  mut->front().set_rhs( 0 );
  mut->front().set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
  ab->add_static_constraint( *mut , "Mutual" );
  own( ab->get_static_constraint_groups() , mut );

  auto frc = new std::vector< FRowConstraint >( x.size() );
  for( Index t = 0 ; t < x.size() ; ++t ) {
   LinearFunction::v_coeff_pair p( 2 );
   p[ 0 ] = std::make_pair( & x[ t ] , double( 1 ) );
   p[ 1 ] = std::make_pair( v_z[ j ] , - double(
		    f_mmcf->get_design_capacity( v_comm[ j ][ t ] , j ) ) );
   ( *frc )[ t ].set_lhs( -Inf< double >() );
   ( *frc )[ t ].set_rhs( 0 );
   ( *frc )[ t ].set_function( new LinearFunction( std::move( p ) , 0 ) );
   }
  ab->add_static_constraint( *frc , "Forcing" );
  own( ab->get_static_constraint_groups() , frc );

  // the bounds 0 <= x^k_j <= min( ubar^k_j , ubar_j ), implied by the two
  // above since z_j <= 1, for a relaxation that only keeps the bounds of
  // the Variable (e.g., that of a BoxSolver, which gives the Lipschitz
  // constants of the Lagrangian function of the sub-Block)
  auto bnd = new std::vector< BoxConstraint >( x.size() );
  for( Index t = 0 ; t < x.size() ; ++t ) {
   ( *bnd )[ t ].set_variable( & x[ t ] , eNoMod );
   ( *bnd )[ t ].set_rhs( std::min(
          double( f_mmcf->get_design_capacity( v_comm[ j ][ t ] , j ) ) ,
          double( f_mmcf->get_design_capacity( j ) ) ) , eNoMod );
   }
  ab->add_static_constraint( *bnd , "Bound" );
  own( ab->get_static_constraint_groups() , bnd );
  }

 // the budget, with the y
 if( f_budget < Inf< Index >() ) {
  auto yb = static_cast< AbstractBlock * >( v_Block[ m ] );
  auto bdg = new std::vector< FRowConstraint >( 1 );
  LinearFunction::v_coeff_pair coeffs( m );
  for( Index j = 0 ; j < m ; ++j )
   coeffs[ j ] = std::make_pair( & ( *p_y )[ j ] , double( 1 ) );
  bdg->front().set_lhs( -Inf< double >() );
  bdg->front().set_rhs( double( f_budget ) );
  bdg->front().set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
  yb->add_static_constraint( *bdg , "Budget" );
  own( yb->get_static_constraint_groups() , bdg );
  }

 // the flow conservation of each commodity k at each node i, out - in =
 // B^k_i, as in the knapsack structure of the MMCFBlock; the nodes that
 // no arc of k touches have none
 std::vector< LinearFunction::v_coeff_pair > fc( nc * n );
 for( Index j = 0 ; j < m ; ++j ) {
  if( Startn[ j ] == Endn[ j ] )
   continue;
  for( Index t = 0 ; t < v_comm[ j ].size() ; ++t ) {
   const Index k = v_comm[ j ][ t ];
   auto xk = & ( *v_x[ j ] )[ t ];
   fc[ k * n + Startn[ j ] - 1 ].push_back( std::make_pair( xk , 1.0 ) );
   fc[ k * n + Endn[ j ] - 1 ].push_back( std::make_pair( xk , -1.0 ) );
   }
  }

 Index cnt = 0;
 for( auto & c : fc )
  if( ! c.empty() )
   ++cnt;
 v_flow.resize( cnt );
 auto f = v_flow.begin();
 for( Index k = 0 ; k < nc ; ++k )
  for( Index i = 0 ; i < n ; ++i ) {
   const double b = B.empty() ? 0 : double( B[ k ][ i ] );
   auto & c = fc[ k * n + i ];
   if( c.empty() ) {
    if( b != 0 )
     throw( std::logic_error( "MMCFNetworkDesignBlock::generate_abstract_"
			      "constraints: a node with a deficit has no "
			      "arc" ) );
    continue;
    }
   f->set_both( b );
   f->set_function( new LinearFunction( std::move( c ) , 0 ) );
   ++f;
   }
 add_static_constraint( v_flow , "Flow" );

 // and the copy constraints z_j - y_j = 0
 v_copy.resize( m );
 for( Index j = 0 ; j < m ; ++j ) {
  LinearFunction::v_coeff_pair p( 2 );
  p[ 0 ] = std::make_pair( v_z[ j ] , double( 1 ) );
  p[ 1 ] = std::make_pair( & ( *p_y )[ j ] , double( -1 ) );
  v_copy[ j ].set_both( 0 );
  v_copy[ j ].set_function( new LinearFunction( std::move( p ) , 0 ) );
  }
 add_static_constraint( v_copy , "Copy" );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::generate_separable_objectives( void )
{
 const Index m = f_mmcf->get_NArcs();
 const auto & C = f_mmcf->get_C();
 const auto & F = f_mmcf->get_F();

 // the costs of the flows in the sub-Block of each arc, the fixed costs in
 // the one of the y
 v_sobj.resize( m + 1 );
 for( Index j = 0 ; j <= m ; ++j ) {
  LinearFunction::v_coeff_pair coeffs;
  if( j < m ) {
   for( Index t = 0 ; t < v_comm[ j ].size() ; ++t )
    if( C[ v_comm[ j ][ t ] ][ j ] != 0 )
     coeffs.push_back( std::make_pair( & ( *v_x[ j ] )[ t ] ,
				       double( C[ v_comm[ j ][ t ] ][ j ] ) ) );
   }
  else
   for( Index i = 0 ; i < m ; ++i )
    if( ( i < F.size() ) && ( F[ i ] != 0 ) )
     coeffs.push_back( std::make_pair( & ( *p_y )[ i ] , double( F[ i ] ) ) );

  v_sobj[ j ].set_function( new LinearFunction( std::move( coeffs ) , 0 ) );
  v_sobj[ j ].set_sense( Objective::eMin , eNoMod );
  v_Block[ j ]->set_objective( & v_sobj[ j ] );
  }
 }

/*--------------------------------------------------------------------------*/

Solution * MMCFNetworkDesignBlock::get_Solution( Configuration * solc ,
						 bool emptys )
{
 auto sol = new ColVariableSolution;
 if( ! emptys )
  sol->read( this );
 return( sol );
 }

/*--------------------------------------------------------------------------*/

void MMCFNetworkDesignBlock::guts_of_destructor( void )
{
 Constraint::clear( v_cuts );
 Constraint::clear( v_flow );
 Constraint::clear( v_copy );
 f_budget_cnst.clear();
 f_obj.clear();
 reset_objective();

 if( f_sub ) {  // the Solver of the hidden copy are its own
  f_sub->unregister_Solvers( true );
  delete f_sub;
  f_sub = nullptr;
  }

 // in kMonolithic and kArc the MMCFBlock is a sub-Block, and Block deletes
 // it; in kSeparable the sub-Block are the AbstractBlock, which delete the
 // containers of their Variable and Constraint, which they have been told
 // how to dispose of [see generate_separable_variables()], and clear their
 // Objective, which is in v_sobj
 const bool mmcfsub = ( ! v_Block.empty() ) && ( v_Block.front() == f_mmcf );
 reset_static_constraints();
 reset_nested_Block();
 if( ! mmcfsub )
  delete f_mmcf;
 f_mmcf = nullptr;

 reset_static_variables();
 reset_dynamic_constraints();
 v_y.clear();
 v_ylast.clear();
 v_x.clear();
 v_z.clear();
 v_comm.clear();
 v_flow.clear();
 v_copy.clear();
 v_sobj.clear();
 p_y = & v_y;
 f_budget = Inf< Index >();
 AR = 0;
 f_form = kMonolithic;
 }

/*--------------------------------------------------------------------------*/
/*------------------ End File MMCFNetworkDesignBlock.cpp -------------------*/
/*--------------------------------------------------------------------------*/
