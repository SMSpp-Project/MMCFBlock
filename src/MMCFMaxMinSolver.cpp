/*--------------------------------------------------------------------------*/
/*----------------------- File MMCFMaxMinSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the MMCFMaxMinSolver class, a Solver of MMCFBlock that
 * computes the max-min fair rates of the commodities by a sequence of Linear
 * Programs.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <memory>
#include <numeric>
#include <stdexcept>

#include "CDASolver.h"
#include "LinearFunction.h"
#include "MMCFMaxMinSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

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
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register MMCFMaxMinSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( MMCFMaxMinSolver );

/*--------------------------------------------------------------------------*/
/*---------------------- CONSTRUCTOR AND DESTRUCTOR ------------------------*/
/*--------------------------------------------------------------------------*/

MMCFMaxMinSolver::~MMCFMaxMinSolver()
{
 drop();
 delete f_bsc;
 delete f_fb_bsc;
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 drop();
 Solver::set_Block( block );
 v_rate.clear();
 v_level.clear();
 v_gap.clear();
 v_closing.clear();
 f_status = kUnEval;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , int value )
{
 auto nonneg = [ & ]( int & f ) {
  if( value < 0 )
   throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: negative " +
                                 int_par_idx2str( par ) ) );
  f = value;
  };

 switch( par ) {
  case( intSearch ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: intSearch "
                                  "must be 0, 1 or 2" ) );
   // the Block of intSearch == 2 is not that of the others
   if( ( value == 2 ) != ( f_search == 2 ) )
    drop();
   f_search = value;
   break;
  case( intScratch ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: intScratch "
                                  "must be 0 or 1" ) );
   f_scratch = value;
   break;
  case( intNewtonArchive ):
   nonneg( f_narch );
   break;
  case( intNewtonRetry ):
   nonneg( f_nretry );
   break;
  case( intNewtonBisect ):
   nonneg( f_nbisect );
   break;
  case( intNewtonClose ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: "
                                  "intNewtonClose must be 0, 1 or 2" ) );
   f_nclose = value;
   break;
  case( intNewtonCut ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: "
                                  "intNewtonCut must be 0 or 1" ) );
   f_ncut = value;
   break;
  case( intLogVerb ):
   f_verb = value;
   break;
  default:
   Solver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , double value )
{
 if( ( par < dblFreezeTol ) || ( par >= dblLastMMSPar ) ) {
  Solver::set_par( par , value );
  return;
  }
 if( ! ( value >= 0 ) )
  throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: negative " +
                                dbl_par_idx2str( par ) ) );
 switch( par ) {
  case( dblFreezeTol ):
   f_tol = value;
   break;
  case( dblLevelTol ):
   f_lvl_tol = value;
   break;
  case( dblNewtonAcc ):
   f_nacc = value;
   break;
  default:  // dblNewtonSigma
   if( value >= 1 )
    throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: "
                                  "dblNewtonSigma must be in [ 0 , 1 )" ) );
   f_nsigma = value;
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_par( idx_type par , std::string && value )
{
 if( ( par != strInnerBSC ) && ( par != strFallbackBSC ) ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }

 BlockSolverConfig * cfg = nullptr;
 if( ! value.empty() ) {
  auto c = Configuration::deserialize( value );
  cfg = dynamic_cast< BlockSolverConfig * >( c );
  if( ! cfg ) {
   delete c;
   throw( std::invalid_argument( "MMCFMaxMinSolver::set_par: unable to "
                                 "create a BlockSolverConfig out of " +
                                 value ) );
   }
  }

 if( par == strFallbackBSC ) {
  drop_lp( f_fb );
  delete f_fb_bsc;
  f_fb_bsc = cfg;
  f_fb_name = std::move( value );
  return;
  }

 drop();
 delete f_bsc;
 f_bsc = cfg;
 f_bsc_name = std::move( value );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int MMCFMaxMinSolver::compute( bool changedvars )
{
 lock();

 // the lock is released also when the inner Solver throws
 struct Release
 {
  MMCFMaxMinSolver * s;
  ~Release() { s->unlock(); }
  } release{ this };

 v_level.clear();
 v_gap.clear();
 v_closing.clear();
 f_nlp = 0;
 f_iter = 0;
 f_has_x = false;
 f_xlp = nullptr;
 f_rejected = 0;
 f_forced = false;
 v_arch_w.clear();
 v_arch_kmu.clear();
 f_arch_next = 0;

 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ! mb )
  return( f_status = kError );

 // the MMCFBlock is only read here, by the copies the linear programs are
 // made of, which have Solvers of their own, hence it is read_lock()-ed for
 // the whole call, unless the identity of this Solver owns it already, and
 // given back however this ends; one that cannot be locked is reported by
 // the return value
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( f_status = kBlockLocked );

 if( f_stale || ( ! f_lp.S ) ) {
  drop();
  if( ! build() )
   return( f_status = kError );
  f_stale = false;
  }

 v_rate.assign( v_comm.size() , 0 );
 v_free.assign( v_comm.size() , true );
 f_nfree = v_comm.size();

 if( f_search == 2 ) {
  f_best = false;
  f_tlo = 0;
  f_status = kOK;
  while( f_nfree )
   if( ! newton_level() ) {
    f_status = kError;
    break;
    }
  restore_inner();
  if( ( f_status == kOK ) && f_forced ) {
   f_status = kLowPrecision;
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: levels closed at t_lo, largest Delta "
           << *std::max_element( v_gap.begin() , v_gap.end() ) << std::endl;
   }
  return( f_status );
  }

 // all the commodities in U, which brings R back to P_0 after a previous
 // compute(), by Modification of the rows and of the slack arcs
 f_lp.bound->set_lhs( 0 );
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  set_state( f_lp , h , v_dem[ h ] , v_dem[ h ] );

 v_dist.assign( 1 , 0 );
 v_dist.insert( v_dist.end() , v_dem.begin() , v_dem.end() );
 std::sort( v_dist.begin() , v_dist.end() );
 v_dist.erase( std::unique( v_dist.begin() , v_dist.end() ) , v_dist.end() );
 f_feas = 0;

 while( f_nfree ) {
  if( f_search ) {
   if( ! search_phase() )
    return( f_status = kError );
   if( ! f_nfree )
    break;
   }
  if( ! linear_step() )
   return( f_status = kError );
  }

 // kLowPrecision if the rates of the frozen pairs were lowered by the
 // Linear Program of strFallbackBSC
 f_status = kOK;
 if( f_forced )
  f_status = kLowPrecision;
 return( f_status );

 }  // end( MMCFMaxMinSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::get_var_solution( Configuration * solc )
{
 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ( ! mb ) || ( ! f_xlp ) || ( ! f_xlp->S ) || ( ! f_has_x ) )
  return;

 // the flows of the arcs of the MMCFBlock, the first ones of the copy,
 // within the capacities [see primal_lo()]
 const double rho = ( f_xlp == & f_lp ) ? f_rho : 1;
 for( Index k = 0 ; k < mb->get_NComm() ; ++k )
  for( Index j = 0 ; j < mb->get_NArcs() ; ++j )
   if( auto x = mb->get_flow_variable( k , j ) )
    if( auto xs = f_xlp->S->get_flow_variable( k , j ) )
     x->set_value( xs->get_value() / rho );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::max_level( const Vec_double & rate ,
                                    const std::vector< bool > & fixed )
{
 if( ( f_search == 2 ) && ( ! f_fb_bsc ) )
  throw( std::logic_error( "MMCFMaxMinSolver::max_level: intSearch 2 with "
                           "no strFallbackBSC" ) );

 if( f_stale || ( ! f_lp.S ) ) {
  drop();
  if( ! build() )
   return( NaN );
  f_stale = false;
  }

 const Index np = v_comm.size();
 if( ( ( ! rate.empty() ) || ( ! fixed.empty() ) ) &&
     ( ( rate.size() != np ) || ( fixed.size() != np ) ) )
  throw( std::invalid_argument( "MMCFMaxMinSolver::max_level: rate and "
                                "fixed must be empty or have " +
                                std::to_string( np ) + " entries" ) );

 if( ( f_search == 2 ) && ( ! f_fb.R ) && ( ! build_fallback() ) )
  return( NaN );

 int st;
 return( lp_level( ( f_search == 2 ) ? f_fb : f_lp ,
                   rate.empty() ? Vec_double( np , 0 ) : rate ,
                   fixed.empty() ? std::vector< bool >( np , false ) : fixed ,
                   st ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

Solver * MMCFMaxMinSolver::new_first( const BlockSolverConfig * bsc )
{
 if( ( ! bsc ) || bsc->get_SolverNames().empty() )
  return( nullptr );
 // deleted if anything throws before it is returned
 std::unique_ptr< Solver > s;
 try {
  s.reset( Solver::new_Solver( bsc->get_SolverNames().front() ) );
  }
 catch( const std::exception & ) {  // not in the build, or it cannot run
  return( nullptr );
  }
 const auto & cfgs = bsc->get_SolverConfigs();
 if( ( ! cfgs.empty() ) && cfgs.front() )
  s->set_ComputeConfig( cfgs.front() );
 return( s.release() );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::zero_costs( MMCFBlock * S )
{
 // the MCFBlock exist once the Variable do
 S->generate_abstract_variables();
 for( Index k = 0 ; k < S->get_NComm() ; ++k ) {
  auto mcf = static_cast< MCFBlock * >( S->get_nested_Block( k ) );
  const auto & Ck = mcf->get_C();
  for( Index j = 0 ; j < Ck.size() ; ++j )
   if( ( Ck[ j ] != 0 ) && ( std::abs( Ck[ j ] ) < Inf< CNumber >() ) )
    mcf->chg_cost( 0 , j , eNoMod , eNoMod );
  }
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::build( void )
{
 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ! ( mb && f_bsc ) )
  return( false );

 // the first Solver of the BlockSolverConfig, deleted if this throws
 std::unique_ptr< Solver > inner( new_first( f_bsc ) );
 if( ! inner )
  return( false );

 // each commodity has one origin or one destination, so that the rate of
 // each pair of an origin and a destination of it (that of the flow of the
 // pair in a flow decomposition) is defined
 const Index nn = mb->get_NNodes();
 const auto & B = mb->get_B();
 for( Index k = 0 ; k < mb->get_NComm() ; ++k ) {
  Index no = 0 , nd = 0;
  for( Index i = 0 ; i < nn ; ++i )
   if( B[ k ][ i ] > 0 )
    ++no;
   else
    if( B[ k ][ i ] < 0 )
     ++nd;
  if( ( no > 1 ) && ( nd > 1 ) )
   throw( std::invalid_argument( "MMCFMaxMinSolver::build: commodity " +
                                 std::to_string( k ) + " has more than one "
                                 "origin and more than one destination" ) );
  }

 // the flow costs count for nothing in the Linear Programs
 auto S = mb->get_slack_copy( 0 );
 zero_costs( S );

 // the rows: one per pair of an origin o and a destination d of a
 // commodity k, in this order, its slack being the flow of k on the hub arc
 // z -> d if k has one origin, on o -> z otherwise [see
 // MMCFBlock::get_slack_copy()], its demand the smaller of the deficits;
 // every slack copy has the same numbering
 const Index m = mb->get_NArcs();
 v_comm.clear();
 v_slack.clear();
 v_dem.clear();
 v_org.clear();
 v_dst.clear();
 for( Index k = 0 ; k < mb->get_NComm() ; ++k ) {
  Index no = 0;
  for( Index i = 0 ; i < nn ; ++i )
   if( B[ k ][ i ] > 0 )
    ++no;
  for( Index o = 0 ; o < nn ; ++o )
   if( B[ k ][ o ] > 0 )
    for( Index d = 0 ; d < nn ; ++d )
     if( B[ k ][ d ] < 0 ) {
      v_comm.push_back( k );
      v_slack.push_back( ( no == 1 ) ? m + nn + d : m + o );
      v_dem.push_back( std::min( B[ k ][ o ] , - B[ k ][ d ] ) );
      v_org.push_back( o );
      v_dst.push_back( d );
      }
  }
 f_dmax = v_dem.empty() ? 0 :
          *std::max_element( v_dem.begin() , v_dem.end() );

 if( f_search < 2 ) {
  build_lp( f_lp , S , f_bsc , inner.release() );
  return( true );
  }

 // V( t ): the slack arcs cost 1, the hub is uncapacitated and so are the
 // arcs whose individual capacity is not below the mutual one, which is
 // redundant
 const auto & U = mb->get_U();
 const auto & UT = mb->get_UTot();
 for( Index k = 0 ; k < S->get_NComm() ; ++k ) {
  auto mcf = static_cast< MCFBlock * >( S->get_nested_Block( k ) );
  const auto & Ck = mcf->get_C();
  for( Index j = 0 ; j < Ck.size() ; ++j ) {
   if( ! ( std::abs( Ck[ j ] ) < Inf< CNumber >() ) )
    continue;
   if( j < m ) {
    const double u = ( U.size() > k ) && ( U[ k ].size() > j ) ?
                     U[ k ][ j ] : Inf< FNumber >();
    if( ( u < Inf< FNumber >() ) && ( u < UT[ j ] ) ) {
     delete S;
     throw( std::invalid_argument( "MMCFMaxMinSolver::build: arc " +
                                   std::to_string( j ) + " has an "
                                   "individual capacity for commodity " +
                                   std::to_string( k ) + ", which "
                                   "intSearch 2 does not handle" ) );
     }
    }
   mcf->chg_ucap( Inf< FNumber >() , j , eNoMod , eNoMod );
   }
  }
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  static_cast< MCFBlock * >( S->get_nested_Block( v_comm[ h ] ) )->
   chg_cost( 1 , v_slack[ h ] , eNoMod , eNoMod );

 // the sign of the deficit of an origin, which r( t ) is given with
 if( ! v_comm.empty() ) {
  auto mcf = static_cast< MCFBlock * >(
                                      S->get_nested_Block( v_comm.front() ) );
  f_sgn = mcf->get_B( v_org.front() ) < 0 ? -1 : 1;
  }

 v_ord.resize( v_comm.size() );
 std::iota( v_ord.begin() , v_ord.end() , Index( 0 ) );
 std::stable_sort( v_ord.begin() , v_ord.end() ,
                   [ & ]( Index a , Index b ) {
                    return( v_dem[ a ] < v_dem[ b ] ); } );
 v_w.assign( v_comm.size() , 0 );
 v_wb.assign( v_comm.size() , 0 );

 S->generate_abstract_constraints();
 S->generate_objective();

 f_lp.S = S;
 f_lp.bsc = f_bsc;
 new_inner( f_lp , inner.release() );
 return( true );

 }  // end( MMCFMaxMinSolver::build )

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::build_lp( LinearLP & L , MMCFBlock * S ,
                                 BlockSolverConfig * bsc , Solver * inner )
{
 L.S = S;
 L.R = new AbstractBlock();
 L.T = new AbstractBlock( L.R );
 L.R->add_nested_Block( L.T );
 L.R->add_nested_Block( S );

 S->generate_abstract_constraints();
 S->generate_objective();

 // t, in T; the containers made here are of the AbstractBlock they are
 // given to, which are told to delete them, as an AbstractBlock deletes
 // only those [see BaseGroup::set_storage_deleter()]
 auto tv = new std::vector< ColVariable >( 1 );
 L.T->add_static_variable( *tv , "t" );
 own( L.T->get_static_variable_groups() , tv );
 L.t = & tv->front();

 // s_k + t <= D_k
 L.rows = new std::vector< FRowConstraint >( v_comm.size() );
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  LinearFunction::v_coeff_pair coeffs( 2 );
  coeffs[ 0 ] = std::make_pair( S->get_flow_variable( v_comm[ h ] ,
                                                      v_slack[ h ] ) ,
                                double( 1 ) );
  coeffs[ 1 ] = std::make_pair( L.t , double( 1 ) );
  auto & row = ( *L.rows )[ h ];
  row.set_lhs( -Inf< double >() , eNoMod );
  row.set_rhs( v_dem[ h ] , eNoMod );
  row.set_function( new LinearFunction( std::move( coeffs ) , 0 ) , eNoMod );
  }
 L.R->add_static_constraint( *L.rows , "Rate" );
 own( L.R->get_static_constraint_groups() , L.rows );

 // d <= t <= max_k D_k, with d = 0 save in the probes: t is bounded for
 // the Lagrangian subproblem of T, and neither bound cuts a level
 auto bv = new std::vector< BoxConstraint >( 1 );
 L.bound = & bv->front();
 L.bound->set_variable( L.t );
 L.bound->set_lhs( 0 , eNoMod );
 L.bound->set_rhs( f_dmax , eNoMod );
 L.T->add_static_constraint( *bv , "Bound" );
 own( L.T->get_static_constraint_groups() , bv );

 // min -t
 LinearFunction::v_coeff_pair oc( 1 , std::make_pair( L.t , double( -1 ) ) );
 L.obj.set_function( new LinearFunction( std::move( oc ) , 0 ) , eNoMod );
 L.obj.set_sense( Objective::eMin , eNoMod );
 L.T->set_objective( & L.obj , eNoMod );

 L.rhs = v_dem;
 const auto & US = S->get_U();
 L.cap.resize( v_comm.size() );
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  L.cap[ h ] = US[ v_comm[ h ] ][ v_slack[ h ] ];

 L.bsc = bsc;
 new_inner( L , inner );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::build_fallback( void )
{
 auto mb = dynamic_cast< MMCFBlock * >( f_Block );
 if( ! mb )
  return( false );
 std::unique_ptr< Solver > inner( new_first( f_fb_bsc ) );
 if( ! inner )
  return( false );

 // a copy of its own: f_lp.S has the costs and the capacities of V( t )
 auto S = mb->get_slack_copy( 0 );
 zero_costs( S );
 build_lp( f_fb , S , f_fb_bsc , inner.release() );
 return( true );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::new_inner( LinearLP & L , Solver * s )
{
 if( ! s )
  s = new_first( L.bsc );
 if( ! s )
  throw( std::runtime_error( "MMCFMaxMinSolver::new_inner: the inner "
                             "Solver cannot be constructed" ) );

 // the new one is registered before the old one goes, so that R always has
 // a Solver and keeps sending its Modification
 auto old = L.inner;

 // the ComputeConfig, set by new_first(), may create Solvers of its own,
 // that the log is passed to
 Block * top = L.R ? static_cast< Block * >( L.R ) : L.S;
 L.inner = s;
 top->register_Solver( L.inner );
 if( f_log )
  L.inner->set_log( f_log );
 L.used = false;

 if( old )
  top->unregister_Solver( old , true );

 // the values that the Newton steps change [see dblNewtonAcc]
 if( ( & L == & f_lp ) && ( f_search == 2 ) ) {
  auto get = [ & ]( const std::string & name ) {
   const auto idx = L.inner->dbl_par_str2idx( name );
   return( idx == Inf< idx_type >() ? NaN : L.inner->get_dbl_par( idx ) );
   };
  f_abs0 = get( "dblAbsAcc" );
  f_rel0 = get( "dblRelAcc" );
  f_cut0 = get( "dblUpCutOff" );
  f_has_gap = ( L.inner->dbl_par_str2idx( "dblCutOffGap" ) !=
                Inf< idx_type >() );
  if( f_has_gap )
   f_gap0 = get( "dblCutOffGap" );
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::drop_lp( LinearLP & L )
{
 if( L.R ) {
  L.R->unregister_Solvers( true );
  delete L.R;  // and the copy, its sub-Block
  }
 else
  if( L.S ) {
   L.S->unregister_Solvers( true );
   delete L.S;
   }
 L.R = nullptr;
 L.S = nullptr;
 L.T = nullptr;
 L.inner = nullptr;
 L.t = nullptr;
 L.rows = nullptr;
 L.bound = nullptr;
 L.used = false;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::drop( void )
{
 drop_lp( f_lp );
 drop_lp( f_fb );
 f_xlp = nullptr;
 f_stale = true;
 f_has_x = false;
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_state( LinearLP & L , Index h , double rhs ,
                                  double cap )
{
 if( L.rhs[ h ] != rhs ) {
  ( *L.rows )[ h ].set_rhs( rhs );
  L.rhs[ h ] = rhs;
  }
 if( L.cap[ h ] != cap ) {
  // both Modification: a :MILPSolver of R reads the abstract
  // representation, an MCFSolver of the MCFBlock (a component of a
  // Lagrangian Solver) the physical one
  auto mcf = static_cast< MCFBlock * >( L.S->get_nested_Block( v_comm[ h ] ) );
  mcf->chg_ucap( cap , v_slack[ h ] , eModBlck , eModBlck );
  L.cap[ h ] = cap;
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_inner_par( const std::string & name ,
                                      double value )
{
 const auto idx = f_lp.inner->dbl_par_str2idx( name );
 if( idx != Inf< idx_type >() )
  f_lp.inner->set_par( idx , value );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::restore_inner( void )
{
 if( ( f_nacc <= 0 ) && ( f_nsigma <= 0 ) )
  return;
 if( ! f_lp.inner )
  return;
 if( ! std::isnan( f_abs0 ) )
  set_inner_par( "dblAbsAcc" , f_abs0 );
 if( ! std::isnan( f_rel0 ) )
  set_inner_par( "dblRelAcc" , f_rel0 );
 if( ! std::isnan( f_cut0 ) )
  set_inner_par( "dblUpCutOff" , f_cut0 );
 if( f_has_gap )
  set_inner_par( "dblCutOffGap" , f_gap0 );
 }

/*--------------------------------------------------------------------------*/

int MMCFMaxMinSolver::solve( LinearLP & L , double acc , double cut ,
                             double gap )
{
 if( f_scratch && L.used )
  new_inner( L );
 L.used = true;

 // the values of this Newton step, after a new inner Solver, if any
 if( ! std::isnan( acc ) ) {
  set_inner_par( "dblAbsAcc" , acc );
  set_inner_par( "dblRelAcc" , std::min( acc , 0.1 ) );
  }
 if( ! std::isnan( cut ) )
  set_inner_par( "dblUpCutOff" , cut );
 if( ( ! std::isnan( gap ) ) && f_has_gap )
  set_inner_par( "dblCutOffGap" , gap );

 const int st = L.inner->compute();
 ++f_nlp;
 f_iter += L.inner->get_elapsed_iterations();

 // the primal solution of a step short of the accuracy too, which gives
 // the level of a Newton step or of a linear step [see primal_lo()]; in
 // the linear method it is not scaled unless linear_step() says so
 const bool newton = ( f_search == 2 ) && ( & L == & f_lp );
 if( ( ( ( st >= kOK ) && ( st < kError ) ) ||
       ( ( & L == & f_lp ) && ( st == kLowPrecision ) ) ) &&
     L.inner->has_var_solution() ) {
  L.inner->get_var_solution();
  f_has_x = true;
  f_xlp = & L;
  if( f_search < 2 )
   f_rho = 1;
  }

 if( f_log && ( f_verb > 0 ) && ( ! newton ) )
  *f_log << "MMCFMaxMinSolver: LP " << std::setw( 5 ) << f_nlp
         << " status " << std::setw( 3 ) << st << " t "
         << std::setprecision( 12 ) << - L.inner->get_lb() << " gap "
         << std::setprecision( 3 ) << L.inner->get_ub() - L.inner->get_lb()
         << " free " << f_nfree << std::endl;

 return( st );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::accepted( LinearLP & L , int st )
{
 // a solution short of the required accuracy (e.g., of a bundle that
 // stalls) is used only if the bounds of the inner Solver certify its
 // value: otherwise it may be far from P_i, and freezing at it would make
 // the next LP empty
 if( st == kLowPrecision ) {
  const auto lb = L.inner->get_lb();
  const auto ub = L.inner->get_ub();
  if( ! ( std::isfinite( lb ) && std::isfinite( ub ) &&
          ( ub - lb <= f_lvl_tol * std::max( 1.0 , std::abs( lb ) ) ) ) ) {
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: uncertified level, bounds [" << lb
           << " , " << ub << "]" << std::endl;
   return( false );
   }
  return( true );
  }
 return( ( st >= kOK ) && ( st < kError ) );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::freeze_by_duals( LinearLP & L , double t ,
                                        bool force )
{
 // freeze the rows of U with a nonzero dual, or the largest one
 auto freeze = [ & ]( Index h ) {
  const double r = std::min( t , v_dem[ h ] );
  if( f_log && ( f_verb > 1 ) )
   *f_log << "MMCFMaxMinSolver: freeze " << h << " at " << r
          << " dual " << ( *L.rows )[ h ].get_dual() << std::endl;
  v_rate[ h ] = r;
  v_free[ h ] = false;
  --f_nfree;
  set_state( L , h , v_dem[ h ] + f_dmax ,
             std::max( 0.0 , v_dem[ h ] - r ) );
  };

 // the threshold is relative to the largest dual of the rows of U, which
 // sum up to 1: a solution in the relative interior of the optimal face
 // (an interior point method, a Lagrangian Solver) shares that among all
 // the pairs at the level, each of which may be far below an absolute one
 Index hmax = Inf< Index >();
 double dmax = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] ) {
   const double d = std::abs( ( *L.rows )[ h ].get_dual() );
   if( ( d > dmax ) || ( hmax == Inf< Index >() ) ) {
    dmax = d;
    hmax = h;
    }
   }

 const double thr = f_tol * dmax;
 bool any = false;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( std::abs( ( *L.rows )[ h ].get_dual() ) > thr ) ) {
   freeze( h );
   any = true;
   }
 if( force && ( ! any ) && ( hmax < v_comm.size() ) )
  freeze( hmax );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::lp_level( LinearLP & L , const Vec_double & rate ,
                                   const std::vector< bool > & fixed ,
                                   int & st )
{
 // the fixed pairs routed at least at their rate, as frozen by
 // linear_step(), the others back in U, as at the beginning of compute()
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( fixed[ h ] )
   set_state( L , h , v_dem[ h ] + f_dmax ,
              std::max( 0.0 , v_dem[ h ] - rate[ h ] ) );
  else
   set_state( L , h , v_dem[ h ] , v_dem[ h ] );
 L.bound->set_lhs( 0 );

 st = solve( L );
 if( st == kInfeasible )
  return( -Inf< double >() );
 if( ! accepted( L , st ) )
  return( NaN );
 return( - L.inner->get_lb() );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::linear_step( void )
{
 f_lp.bound->set_lhs( 0 );

 // a Linear Program that is not accepted, or whose primal solution has a
 // frozen pair lose more than dblLevelTol, is solved again by the Solver
 // of strFallbackBSC, if any
 const int st = solve( f_lp );
 if( ! accepted( f_lp , st ) )
  return( linear_fallback() );

 auto cda = dynamic_cast< CDASolver * >( f_lp.inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::linear_step: the inner "
                           "Solver gives no dual values" ) );
 if( ! cda->has_dual_solution() )
  return( false );
 cda->get_dual_solution();

 // the value of P_i, a lower bound of -t also for a Lagrangian Solver,
 // whose primal t is a convex combination
 const double t = - f_lp.inner->get_lb();

 // the level is the one that the primal solution, scaled, certifies,
 // if it is farther than dblLevelTol from t (an exact Solver, whose
 // solution is feasible within its tolerances, gives t); without a primal
 // solution, t
 double tc = t;
 if( f_lp.inner->has_var_solution() ) {
  const double g = primal_lo( t , true );
  if( g == -Inf< double >() ) {
   if( f_log )
    *f_log << "MMCFMaxMinSolver: LP " << f_nlp << ", a frozen pair loses "
           << "more than dblLevelTol of its rate" << std::endl;
   return( linear_fallback() );
   }
  if( ! ( std::abs( g - t ) <= f_lvl_tol * std::max( 1.0 , t ) ) )
   tc = g;
  }
 else
  if( f_log )
   *f_log << "MMCFMaxMinSolver: LP " << f_nlp << " has no primal solution, "
          << "level " << t << " not certified" << std::endl;

 v_level.push_back( tc );
 v_gap.push_back( std::max( 0.0 , t - tc ) );
 v_closing.push_back( eClosed );

 freeze_by_duals( f_lp , tc );
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::search_phase( void )
{
 const Index last = v_dist.size() - 1;

 // the feasibility problem of d: t >= d, the rows of U with D_k < d given
 // D_k, the others back to s_k + t <= D_k; 1 if feasible, 0 if not, -1
 // if the inner Solver fails
 auto probe = [ & ]( double d ) {
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( v_free[ h ] ) {
    if( v_dem[ h ] < d )
     set_state( f_lp , h , v_dem[ h ] + f_dmax , 0 );
    else
     set_state( f_lp , h , v_dem[ h ] , v_dem[ h ] );
    }
  f_lp.bound->set_lhs( d );
  const int st = solve( f_lp );
  if( ( st == kInfeasible ) || ( st == kUnbounded ) )
   return( 0 );
  if( ( st < kOK ) || ( st >= kError ) )
   return( -1 );
  // a lower bound above -d proves that t >= d cannot hold
  if( - f_lp.inner->get_lb() < d - f_tol * std::max( 1.0 , d ) )
   return( 0 );
  return( 1 );
  };

 // exponential search from the last feasible index
 Index feas = f_feas;
 Index infeas = f_feas;
 Index diff = 1;
 bool found = false;
 for( ; ; ) {
  infeas = std::min( f_feas + diff , last );
  const int p = probe( v_dist[ infeas ] );
  if( p < 0 )
   return( false );
  if( p == 0 ) {
   found = true;
   break;
   }
  feas = infeas;
  if( infeas >= last )
   break;
  diff *= 2;
  }

 // binary search between the two
 if( found )
  while( infeas - feas > 1 ) {
   const Index cur = ( feas + infeas + 1 ) / 2;
   const int p = probe( v_dist[ cur ] );
   if( p < 0 )
    return( false );
   if( p )
    feas = cur;
   else
    infeas = cur;
   }

 // the rows of U with D_k <= the last feasible demand get D_k, the others
 // are back in U
 const double df = v_dist[ feas ];
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] ) {
   if( ( df > 0 ) && ( v_dem[ h ] <= df ) ) {
    v_rate[ h ] = v_dem[ h ];
    v_free[ h ] = false;
    --f_nfree;
    set_state( f_lp , h , v_dem[ h ] + f_dmax , 0 );
    }
   else
    set_state( f_lp , h , v_dem[ h ] , v_dem[ h ] );
   }
 f_lp.bound->set_lhs( 0 );
 f_feas = feas;

 return( true );

 }  // end( MMCFMaxMinSolver::search_phase )

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::set_deficits( double t )
{
 // the rows of a commodity are contiguous [see build()]
 const Index nn = f_lp.S->get_NNodes();
 std::vector< double > b( nn );
 for( Index h = 0 ; h < v_comm.size() ; ) {
  const Index k = v_comm[ h ];
  std::fill( b.begin() , b.end() , 0 );
  for( ; ( h < v_comm.size() ) && ( v_comm[ h ] == k ) ; ++h ) {
   const double r = v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ];
   b[ v_org[ h ] ] += f_sgn * r;
   b[ v_dst[ h ] ] -= f_sgn * r;
   }

  auto mcf = static_cast< MCFBlock * >( f_lp.S->get_nested_Block( k ) );
  Index i = 0;
  while( ( i < nn ) && ( mcf->get_B( i ) == b[ i ] ) )
   ++i;
  // both Modification [see set_state()]
  if( i < nn )
   mcf->chg_dfcts( Block::MF_dbl_sp( b ) , Block::Range( 0 , nn ) ,
                   eModBlck , eModBlck );
  }
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::read_prices( void )
{
 // mu: the duals of the mutual capacity constraints, which only the
 // original arcs have
 const auto & UT = f_lp.S->get_UTot();
 f_kmu = 0;
 for( Index j = 0 ; j < UT.size() ; ++j )
  if( UT[ j ] < Inf< FNumber >() )
   if( auto c = f_lp.S->get_mutual_constraint( j ) )
    f_kmu += UT[ j ] * std::abs( c->get_dual() );

 // the potentials of the MCFBlock, whose arcs go from the destinations to
 // the origins when f_sgn > 0 [see MMCFBlock::get_slack_copy()]: their
 // difference is at most the distance with lengths mu, and at most 1 along
 // the hub
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  auto mcf = static_cast< MCFBlock * >(
                                   f_lp.S->get_nested_Block( v_comm[ h ] ) );
  const double w = f_sgn * ( mcf->get_pi( v_org[ h ] ) -
                             mcf->get_pi( v_dst[ h ] ) );
  v_w[ h ] = ( w > 0 ) ? std::min( 1.0 , w ) : 0;
  }
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::ell( double t , const Vec_double & w , double kmu )
 const
{
 double l = - kmu;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  l += ( v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ] ) * w[ h ];
 return( l );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::nfree_check( Index nfree ) const
{
 if( f_nfree < nfree )
  return( true );

 // no multiplier tells any commodity of U blocked at the level
 if( f_log && ( f_verb > 0 ) )
  *f_log << "MMCFMaxMinSolver: no commodity frozen at level "
         << v_level.back() << std::endl;
 return( false );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::ell_eps( const Vec_double & w , double kmu ) const
{
 // the size of the terms of ell( t ) up to the largest demand
 double s = kmu;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  s += ( v_free[ h ] ? v_dem[ h ] : v_rate[ h ] ) * w[ h ];
 return( 1e-9 * std::max( 1.0 , s ) );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::comp_acc( void ) const
{
 auto acc = []( const Solver * s ) {
  const auto idx = s->dbl_par_str2idx( "dblRelAcc" );
  if( idx == Inf< idx_type >() )
   return( 0.0 );
  const double a = s->get_dbl_par( idx );
  return( ( a > 0 ) ? a : 0.0 );  // NaN gives 0
  };

 // the Solvers of the components, in the whole tree below the slack copy
 double c = 0;
 std::vector< const Block * > stack( f_lp.S->get_nested_Blocks().begin() ,
                                     f_lp.S->get_nested_Blocks().end() );
 while( ! stack.empty() ) {
  auto b = stack.back();
  stack.pop_back();
  for( auto s : b->get_registered_solvers() )
   c = std::max( c , acc( s ) );
  for( auto n : b->get_nested_Blocks() )
   stack.push_back( n );
  }

 return( ( f_rel0 > 0 ? f_rel0 : 0.0 ) + c );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::cut_margin( double l ) const
{
 // the dblCutOffGap g and the dblUpCutOff L of the inner Solver: stopped
 // at L with g, its bound may be g | l - L | away from its value at the
 // multipliers [see dblCutOffGap of BundleSolver]
 auto par = [ & ]( const char * name ) {
  const auto idx = f_lp.inner->dbl_par_str2idx( name );
  return( ( idx == Inf< idx_type >() ) ? NaN :
          f_lp.inner->get_dbl_par( idx ) );
  };
 const double g = par( "dblCutOffGap" );
 const double L = par( "dblUpCutOff" );
 if( ! ( std::isfinite( g ) && ( g > 0 ) && std::isfinite( L ) ) )
  return( 0 );
 return( g * std::abs( l - L ) );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::root( const Vec_double & w , double kmu ) const
{
 // ell( t ) = acc + rem t between two consecutive demands of U
 double acc = - kmu;
 double rem = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] )
   rem += w[ h ];
  else
   acc += v_rate[ h ] * w[ h ];

 double prev = 0;
 for( auto h : v_ord ) {
  if( ! v_free[ h ] )
   continue;
  const double d = v_dem[ h ];
  if( acc + rem * d > ell_eps( w , kmu ) )
   return( rem > 0 ? std::max( prev , - acc / rem ) : prev );
  acc += d * w[ h ];
  rem -= w[ h ];
  prev = d;
  }

 return( Inf< double >() );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::primal_lo( double t , bool linear )
{
 // rho, the largest ratio between the load of an arc and its capacity,
 // and in R also between the flow of a commodity and its individual one
 const auto & UT = f_lp.S->get_UTot();
 const Index nk = f_lp.S->get_NComm();
 f_rho = 1;
 for( Index j = 0 ; j < UT.size() ; ++j ) {
  if( ! ( UT[ j ] < Inf< FNumber >() ) )
   continue;
  double load = 0;
  for( Index k = 0 ; k < nk ; ++k )
   if( auto x = f_lp.S->get_flow_variable( k , j ) )
    load += x->get_value();
  f_rho = std::max( f_rho , load / UT[ j ] );
  }
 if( linear ) {
  const auto & US = f_lp.S->get_U();
  const Index m = static_cast< MMCFBlock * >( f_Block )->get_NArcs();
  for( Index k = 0 ; k < std::min( nk , Index( US.size() ) ) ; ++k )
   for( Index j = 0 ; j < std::min( m , Index( US[ k ].size() ) ) ; ++j )
    if( ( US[ k ][ j ] > 0 ) && ( US[ k ][ j ] < Inf< FNumber >() ) )
     if( auto x = f_lp.S->get_flow_variable( k , j ) )
      f_rho = std::max( f_rho , x->get_value() / US[ k ][ j ] );
  }

 // what each pair gets: its deficit (r_k in V( t ), D_k in R) minus its
 // slack, divided by rho; a loss within dblLevelTol max{ 1 , r_k }, in R
 // max{ 1 , D_k }, counting as none, save for the pairs of U in R, which
 // give the level whatever it is
 double tl = linear ? Inf< double >() : t;
 for( Index h = 0 ; h < v_comm.size() ; ++h ) {
  const double r = v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ];
  auto x = f_lp.S->get_flow_variable( v_comm[ h ] , v_slack[ h ] );
  const double g = ( ( linear ? v_dem[ h ] : r ) -
                     ( x ? x->get_value() : 0 ) ) / f_rho;
  if( linear && v_free[ h ] ) {
   tl = std::min( tl , g );
   continue;
   }
  if( g >= r - f_lvl_tol * std::max( 1.0 , linear ? v_dem[ h ] : r ) )
   continue;
  if( ! v_free[ h ] )
   return( -Inf< double >() );
  tl = std::min( tl , g );
  }

 return( tl );
 }

/*--------------------------------------------------------------------------*/

void MMCFMaxMinSolver::archive_certificate( void )
{
 if( f_narch <= 0 )
  return;
 if( v_arch_w.size() < Index( f_narch ) ) {
  v_arch_w.push_back( v_w );
  v_arch_kmu.push_back( f_kmu );
  return;
  }
 if( f_arch_next >= v_arch_w.size() )
  f_arch_next = 0;
 v_arch_w[ f_arch_next ] = v_w;
 v_arch_kmu[ f_arch_next ] = f_kmu;
 ++f_arch_next;
 }

/*--------------------------------------------------------------------------*/

Index MMCFMaxMinSolver::freeze_newton( double t_lo , double dbound ,
                                       bool apply )
{
 auto freeze = [ & ]( Index h , double r , double g ) {
  if( f_log && ( f_verb > 1 ) )
   *f_log << "MMCFMaxMinSolver: freeze " << h << " at " << r << " bound "
          << g << std::endl;
  v_rate[ h ] = r;
  v_free[ h ] = false;
  --f_nfree;
  };

 // the commodities of U whose demand is at most dbound get it
 Index n = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( v_dem[ h ] <= dbound ) ) {
   ++n;
   if( apply )
    freeze( h , v_dem[ h ] , 0 );
   }
 if( ( n && ( ! apply ) ) || ( ! f_nfree ) )
  return( n );

 // the others: sigma_k <= t_lo + ( B - t_lo C ) / w_k with the multipliers
 // of a certificate, B - t_lo C being -ell( t_lo ) >= 0 up to the rounding,
 // and k is frozen at t_lo if this is within dblFreezeTol for any of them:
 // that of t_hi, and those kept whose root is not below t_lo
 const double tol = f_tol * std::max( 1.0 , t_lo );
 Vec_double bnd( v_comm.size() , Inf< double >() );
 auto use = [ & ]( const Vec_double & w , double kmu ) {
  double B = kmu;
  double C = 0;
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( v_free[ h ] )
    C += w[ h ];
   else
    B -= v_rate[ h ] * w[ h ];
  const double gap = std::max( B - t_lo * C , 0.0 ) +
                     1e-12 * std::max( 1.0 , kmu );
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( v_free[ h ] && ( w[ h ] > 0 ) && ( gap <= tol * w[ h ] ) )
    bnd[ h ] = std::min( bnd[ h ] , gap / w[ h ] );
  };

 if( f_best )
  use( v_wb , f_kmub );
 for( Index c = 0 ; c < v_arch_w.size() ; ++c ) {
  if( ell( t_lo , v_arch_w[ c ] , v_arch_kmu[ c ] ) >
      ell_eps( v_arch_w[ c ] , v_arch_kmu[ c ] ) ) {
   if( apply && f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: kept certificate " << c << " has its "
           << "root below t_lo " << t_lo << ", not used" << std::endl;
   continue;
   }
  use( v_arch_w[ c ] , v_arch_kmu[ c ] );
  }

 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( bnd[ h ] < Inf< double >() ) ) {
   ++n;
   if( apply )
    freeze( h , t_lo , bnd[ h ] );
   }

 return( n );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::newton_forced( double t_lo , double t_hi )
{
 push_level( t_lo , t_hi - t_lo , eForced );
 f_forced = true;
 const Index nfree = f_nfree;

 if( f_log && ( f_verb > 0 ) )
  *f_log << "MMCFMaxMinSolver: level closed at t_lo " << t_lo << " (t_hi "
         << t_hi << ")" << std::endl;

 // at their demand those with D_h <= t_lo, the others by the rule of
 // dblFreezeTol, or at least the one of largest weight of the certificate
 // of t_hi
 freeze_newton( t_lo , t_lo , true );
 if( ( f_nfree == nfree ) && f_best ) {
  Index hmax = Inf< Index >();
  double wmax = 0;
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( v_free[ h ] && ( v_wb[ h ] > wmax ) ) {
    wmax = v_wb[ h ];
    hmax = h;
    }
  if( hmax < v_comm.size() ) {
   if( f_log && ( f_verb > 1 ) )
    *f_log << "MMCFMaxMinSolver: freeze " << hmax << " at " << t_lo
           << " weight " << wmax << std::endl;
   v_rate[ hmax ] = t_lo;
   v_free[ hmax ] = false;
   --f_nfree;
   }
  }

 return( nfree_check( nfree ) );
 }

/*--------------------------------------------------------------------------*/

double MMCFMaxMinSolver::fallback_lp( int & st , Vec_double & rr )
{
 // the frozen pairs at their rates, or, if these are not routable, at
 // the rates lowered by dblLevelTol max{ 1 , rate }, which go in rr
 std::vector< bool > fixed( v_comm.size() );
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  fixed[ h ] = ! v_free[ h ];
 rr.clear();
 double ts = lp_level( f_fb , v_rate , fixed , st );
 if( ts == -Inf< double >() ) {
  rr = v_rate;
  for( Index h = 0 ; h < v_comm.size() ; ++h )
   if( fixed[ h ] )
    rr[ h ] = std::max( 0.0 , rr[ h ] - f_lvl_tol *
                        std::max( 1.0 , rr[ h ] ) );
  ts = lp_level( f_fb , rr , fixed , st );
  }
 return( ts );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::linear_fallback( void )
{
 if( ! f_fb_bsc )
  return( false );
 if( ( ! f_fb.R ) && ( ! build_fallback() ) ) {
  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: no Solver of strFallbackBSC in this build"
          << std::endl;
  return( false );
  }

 int st;
 Vec_double rr;
 const double ts = fallback_lp( st , rr );
 const bool relaxed = ! rr.empty();
 if( ! std::isfinite( ts ) ) {
  if( f_log )
   *f_log << "MMCFMaxMinSolver: LP " << f_nlp << ", fallback LP status "
          << st << " value " << ts << ( relaxed ? " relaxed" : "" )
          << std::endl;
  return( false );
  }

 auto cda = dynamic_cast< CDASolver * >( f_fb.inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::linear_fallback: the Solver "
                           "of strFallbackBSC gives no dual values" ) );
 if( ! cda->has_dual_solution() )
  return( false );
 cda->get_dual_solution();

 // the lowered rates are those of the frozen pairs from now on, as R has
 // to be feasible with them
 if( relaxed ) {
  v_rate = std::move( rr );
  f_forced = true;
  }
 push_level( ts , 0 , relaxed ? eFallbackRelaxed : eFallback );
 const Index nfree = f_nfree;
 freeze_by_duals( f_fb , ts );

 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( ! v_free[ h ] )
   set_state( f_lp , h , v_dem[ h ] + f_dmax ,
              std::max( 0.0 , v_dem[ h ] - v_rate[ h ] ) );

 if( f_log && ( f_verb > 0 ) )
  *f_log << "MMCFMaxMinSolver: fallback LP t " << std::setprecision( 12 )
         << ts << " frozen " << nfree - f_nfree
         << ( relaxed ? " relaxed" : "" ) << std::endl;

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::newton_fallback( double t_lo , double t_hi )
{
 if( ! f_fb_bsc ) {
  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: intNewtonClose 2 with no strFallbackBSC, "
          << "level closed at t_lo" << std::endl;
  return( newton_forced( t_lo , t_hi ) );
  }
 if( ( ! f_fb.R ) && ( ! build_fallback() ) ) {
  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: no Solver of strFallbackBSC in this build, "
          << "level closed at t_lo" << std::endl;
  return( newton_forced( t_lo , t_hi ) );
  }

 // the max-min value of the free pairs given the frozen ones at their
 // rates, or at those lowered by the losses that primal_lo() forgives
 int st;
 Vec_double rr;
 const double ts = fallback_lp( st , rr );
 const bool relaxed = ! rr.empty();
 if( ! std::isfinite( ts ) ) {
  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: fallback LP status " << st << " value "
          << ts << ( relaxed ? " relaxed" : "" ) << std::endl;
  return( false );
  }

 auto cda = dynamic_cast< CDASolver * >( f_fb.inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::newton_fallback: the Solver "
                           "of strFallbackBSC gives no dual values" ) );
 if( ! cda->has_dual_solution() )
  return( false );
 cda->get_dual_solution();

 push_level( ts , 0 , relaxed ? eFallbackRelaxed : eFallback );
 const Index nfree = f_nfree;

 // the free pairs with D_h <= t* are at their demand, as t <= D_h holds
 // for each of them, the others are frozen by the duals of their rows,
 // which may all be 0 if the demands alone bound t*
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] && ( v_dem[ h ] <= ts * ( 1 + 1e-9 ) ) ) {
   v_rate[ h ] = v_dem[ h ];
   v_free[ h ] = false;
   --f_nfree;
   }
 const Index ndem = nfree - f_nfree;
 if( f_nfree )
  freeze_by_duals( f_fb , ts , ndem == 0 );

 if( f_log && ( f_verb > 0 ) )
  *f_log << "MMCFMaxMinSolver: fallback LP t " << std::setprecision( 12 )
         << ts << " (t_lo " << t_lo << " t_hi " << t_hi << ") demand "
         << ndem << " at t " << nfree - f_nfree - ndem
         << ( relaxed ? " relaxed" : "" ) << std::endl;

 return( nfree_check( nfree ) );
 }

/*--------------------------------------------------------------------------*/

bool MMCFMaxMinSolver::newton_level( void )
{
 // the start: the largest demand of U, or the lowest root of the
 // multipliers of the previous level and of those kept, if lower
 double dU = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  if( v_free[ h ] )
   dU = std::max( dU , v_dem[ h ] );

 double t = dU;
 // a root not above the previous level is the rounding of multipliers
 // that price no commodity of U, which could certify nothing new
 const double thr = f_tlo + f_lvl_tol * std::max( 1.0 , f_tlo );
 if( f_best ) {
  const double r = root( v_wb , f_kmub );
  if( ( r < t ) && ( r > thr ) )
   t = r;
  else
   f_best = false;
  }
 for( Index c = 0 ; c < v_arch_w.size() ; ++c ) {
  const double r = root( v_arch_w[ c ] , v_arch_kmu[ c ] );
  if( ( r < t ) && ( r > thr ) ) {
   t = r;
   v_wb = v_arch_w[ c ];
   f_kmub = v_arch_kmu[ c ];
   f_best = true;
   }
  }
 double t_hi = t;
 double t_lo = std::min( f_tlo , t );

 auto cda = dynamic_cast< CDASolver * >( f_lp.inner );
 if( ! cda )
  throw( std::logic_error( "MMCFMaxMinSolver::newton_level: the inner "
                           "Solver gives no dual values" ) );

 // the inexact steps, the bilateral test of the certificates, the closing
 // and the resumption of a level [see dblNewtonAcc, dblNewtonSigma,
 // intNewtonArchive, intNewtonRetry, intNewtonBisect, intNewtonClose]
 const bool bilateral = ( f_narch > 0 ) || ( f_nsigma > 0 );
 const bool resume = ( f_nretry > 0 ) || ( f_nbisect > 0 ) ||
                     ( f_nclose > 0 );
 int retry = f_nretry;
 int bisect = f_nbisect;
 double alpha = f_nacc;
 bool tightened = false;
 bool closing = false;
 const double eps0 = std::min( f_abs0 , f_rel0 );

 // the sum of the demands of U and of the rates of the frozen pairs
 double sumd = 0;
 for( Index h = 0 ; h < v_comm.size() ; ++h )
  sumd += v_free[ h ] ? v_dem[ h ] : v_rate[ h ];
 const double Lj = 2e-9 * std::max( 1.0 , 2 * sumd );
 const double g = ( f_nsigma > 0 ) ? ( 1 - f_nsigma ) / f_nsigma : NaN;

 // the level is closed at t_lo by Newton (true), it fails (false), or
 // it is closed by intNewtonClose (the return value of that)
 enum { eGoOn , eClose , eFail , eSpent } how = eGoOn;

 for( ; ; ) {
  set_deficits( t );

  // the accuracy, the cutoff and the margin of this step
  double acc = NaN;
  double cut = NaN;
  double gap = NaN;
  if( ( f_nacc > 0 ) || ( f_nsigma > 0 ) ) {
   double C = 0;
   double wmax = 0;
   if( f_best )
    for( Index h = 0 ; h < v_comm.size() ; ++h )
     if( v_free[ h ] ) {
      C += v_wb[ h ];
      wmax = std::max( wmax , v_wb[ h ] );
      }
   if( C < 1e-9 ) {
    C = f_nfree;
    wmax = 1;
    }
   const double M = std::max( 1.0 , t );
   if( f_nacc > 0 )
    acc = closing ?
          std::max( alpha * std::min( f_lvl_tol , f_tol * wmax / C ) * M * C ,
                    eps0 ) :
          std::max( alpha * f_lvl_tol * M * C , eps0 );
   if( f_nsigma > 0 ) {
    if( closing )
     cut = Inf< double >();
    else
     if( f_ncut == 0 ) {
      cut = Lj;
      gap = g;
      }
     else {
      // the rule (c): no cutoff before the first certificate, then
      // 0.1 ( t - t_lo ) C if above the accuracy and the rounding
      double sr = 0;
      for( Index h = 0 ; h < v_comm.size() ; ++h )
       sr += v_free[ h ] ? std::min( t , v_dem[ h ] ) : v_rate[ h ];
      const double cj = 0.1 * ( t - t_lo ) * C;
      const double e = std::isnan( acc ) ? eps0 : acc;
      cut = ( f_best && ( cj > e + 2e-9 * std::max( 1.0 , sr ) ) ) ?
            cj : Inf< double >();
      gap = Inf< double >();
      }
    }
   }

  // any multipliers give a valid bound, and any primal solution, scaled,
  // a valid level: a step short of the accuracy (as a bundle near t^*,
  // where V( t ) = 0 has no relative accuracy) is used anyway
  int st = solve( f_lp , acc , cut , gap );
  if( ( st == kCutOff ) && ( ! cda->has_dual_solution() ) &&
      ( cut < Inf< double >() ) ) {
   // the same step with no cutoff, which can stop only once
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: Newton step at t " << t << " stopped at "
           << "the cutoff with no dual solution, repeated without"
           << std::endl;
   st = solve( f_lp , acc , Inf< double >() , gap );
   }
  const bool used = ( ( st >= kOK ) && ( st < kError ) ) ||
                    ( st == kLowPrecision );
  if( ( ! used ) || ( ! cda->has_dual_solution() ) ) {
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: Newton step at t " << t << " ends with "
           << "status " << st << ( cda->has_dual_solution() ? "" :
                                   ", no dual solution" ) << std::endl;
   return( false );
   }
  cda->get_dual_solution();
  read_prices();

  const double t_hi0 = t_hi;
  const double t_lo0 = t_lo;

  // ell( t ) > 0 proves t > t^*, and its root is an upper bound
  // (a root below the previous level, which t^* cannot be, is the
  // rounding of multipliers that price nothing of U); with the bilateral
  // test, ell( t ) has to agree with the dual value of the inner Solver,
  // both being at the same multipliers
  const double l = ell( t , v_w , f_kmu );
  const double le = ell_eps( v_w , f_kmu );
  if( l > le ) {
   bool ok = true;
   if( bilateral ) {
    const double lb = f_lp.inner->get_lb();
    const double tol = 4 * le + comp_acc() * ( le / 1e-9 ) +
                       ( ( st == kCutOff ) ? cut_margin( l ) : 0.0 );
    if( ! ( std::abs( l - lb ) <= tol ) ) {
     ok = false;
     ++f_rejected;
     if( f_log )
      *f_log << "MMCFMaxMinSolver: certificate rejected at t "
             << std::setprecision( 12 ) << t << ", ell " << l
             << " dual value " << lb << ", tolerance " << tol
             << std::endl;
     }
    }
   if( ok ) {
    archive_certificate();
    const double r = root( v_w , f_kmu );
    if( ( r < t_hi ) &&
        ( r >= f_tlo - f_lvl_tol * std::max( 1.0 , f_tlo ) ) ) {
     t_hi = r;
     v_wb = v_w;
     f_kmub = f_kmu;
     f_best = true;
     }
    }
   }

  // the primal solution, if any, is a lower bound
  if( f_lp.inner->has_var_solution() )
   t_lo = std::max( t_lo , primal_lo( t ) );
  t_lo = std::min( t_lo , t_hi );

  if( f_log && ( f_verb > 0 ) )
   *f_log << "MMCFMaxMinSolver: Newton " << std::setw( 5 ) << f_nlp
          << " status " << std::setw( 3 ) << st << " t "
          << std::setprecision( 12 ) << t << " V >= "
          << f_lp.inner->get_lb() << " t_hi " << t_hi << " t_lo " << t_lo
          << " rho " << std::setprecision( 6 ) << f_rho << " free "
          << f_nfree << std::endl;

  if( t_hi - t_lo <= f_lvl_tol * std::max( 1.0 , t_lo ) ) {
   // closed, unless no pair of U would be frozen: then a closing step at
   // t_hi, or a bisection, if the budgets allow; with no budget, once,
   // the step at t_hi that Newton would do next
   if( freeze_newton( t_lo , t_hi , false ) ) {
    how = eClose;
    break;
    }
   if( ! resume ) {
    if( ( ! closing ) && ( t_hi < t ) ) {
     closing = true;
     t = t_hi;
     continue;
     }
    how = eClose;
    break;
    }
   if( retry > 0 ) {
    --retry;
    closing = true;
    t = t_hi;
    continue;
    }
   closing = false;
   if( bisect > 0 ) {
    --bisect;
    t = ( t_lo + t_hi ) / 2;
    continue;
    }
   how = f_nclose ? eSpent : eClose;
   break;
   }
  closing = false;

  // no progress: the multipliers of the inner Solver cannot tell t from
  // t^*, and the primal solution cannot certify it
  const bool progress = resume ?
   ( ( t_hi < t_hi0 - 1e-12 * std::max( 1.0 , t_hi0 ) ) ||
     ( t_lo > t_lo0 + 1e-12 * std::max( 1.0 , t_lo0 ) ) ) :
   ( t_hi < t - 1e-12 * std::max( 1.0 , t ) );
  if( ! progress ) {
   if( resume ) {
    // the same step again if the inner Solver was stopped, or once with
    // a tighter accuracy if it was optimal, else a bisection
    if( ( retry > 0 ) && ( ( st == kStopIter ) || ( st == kStopTime ) ||
                           ( st == kLowPrecision ) ) ) {
     --retry;
     continue;
     }
    if( ( retry > 0 ) && ( st == kOK ) && ( ! tightened ) &&
        ( f_nacc > 0 ) ) {
     --retry;
     alpha /= 100;
     tightened = true;
     continue;
     }
    if( bisect > 0 ) {
     --bisect;
     t = ( t_lo + t_hi ) / 2;
     continue;
     }
    if( f_nclose ) {
     how = eSpent;
     break;
     }
    }
   if( f_log && ( f_verb > 0 ) )
    *f_log << "MMCFMaxMinSolver: uncertified level, bounds [" << t_lo
           << " , " << t_hi << "]" << std::endl;
   return( false );
   }
  t = t_hi;
  }

 // the budgets are spent with no pair to freeze
 if( how == eSpent )
  return( ( f_nclose == 2 ) ? newton_fallback( t_lo , t_hi ) :
                              newton_forced( t_lo , t_hi ) );

 push_level( t_lo , t_hi - t_lo , eClosed );
 const Index nfree = f_nfree;
 freeze_newton( t_lo , t_hi , true );
 return( nfree_check( nfree ) );

 }  // end( MMCFMaxMinSolver::newton_level )

/*--------------------------------------------------------------------------*/
/*---------------------- End File MMCFMaxMinSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
