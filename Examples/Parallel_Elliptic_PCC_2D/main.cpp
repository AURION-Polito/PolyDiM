// _LICENSE_HEADER_
//
// Copyright (C) 2019 - 2025.
// Terms register on the GPL-3.0 license.
//
// This file can be redistributed and/or modified under the license terms.
//
// See top level LICENSE file for more details.
//
// This file can be used citing references in CITATION.cff file.

#include "Eigen_LUSolver.hpp"
#include "MeshDAOExporterToCsv.hpp"
#include "MeshMatricesDAO_mesh_connectivity_data.hpp"
#include "VTKUtilities.hpp"
#include "VtkMeshExporter.hpp"
#include "program_utilities.hpp"
#include "test_definition.hpp"
#include "MpiParallelEnvironment.hpp"
#include "MpiProcess.hpp"

int main(int argc, char **argv)
{
  Gedim::MpiParallelEnvironment::Initialize<Gedim::MpiProcess>(argc,
                                                               argv);

  const auto& process = Gedim::MpiParallelEnvironment::Process();

  Polydim::examples::Parallel_Elliptic_PCC_2D::Program_configuration config;

  if (!Gedim::Output::FileExists("./Parameters.ini"))
    Gedim::Configurations::ExportToIni("./Parameters.ini", false);
  else
    Gedim::Configurations::InitializeFromIni("./Parameters.ini");

  Gedim::Configurations::Initialize(argc, argv);

  /// Create folders
  const std::string exportFolder = config.ExportFolder();
  Gedim::Output::CreateFolder(exportFolder);

  const std::string exportCsvFolder = exportFolder + "/Csv";
  Gedim::Output::CreateFolder(exportCsvFolder);
  const std::string exportVtuFolder = exportFolder + "/Paraview";
  Gedim::Output::CreateFolder(exportVtuFolder);

  const std::string logFolder = exportFolder + "/Log";

  /// Set Profiler
  Gedim::Profiler::ActivateProfiler = true;

  /// Set Log folder
  Gedim::Output::CreateFolder(logFolder);
  Gedim::LogFile::LogFolder = logFolder;

  /// Export Configuration of the following Run
  Gedim::Configurations::ExportToIni(exportFolder + "/Parameters.ini", false);

  /// Set problem
  Gedim::Output::PrintGenericMessage("SetProblem...", true);
  Gedim::Profiler::StartTime("SetProblem");

  const auto test = Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::create_test(config);
  const auto domain = test->domain();
  const auto boundary_info = test->boundary_info();

  if (config.ExportFormat()[1] &&
      process.Rank() == 0)
  {
    Gedim::VTKUtilities vtkUtilities;
    vtkUtilities.AddPolygon(domain.vertices);
    vtkUtilities.Export(exportVtuFolder + "/Domain.vtu");
    Gedim::Output::PrintGenericMessage(Gedim::Output::MagentaColor + "Domain is exported in: " + exportVtuFolder +
                                       "/Domain.vtu" + Gedim::Output::EndColor,
                                       true);
  }

  Gedim::Profiler::StopTime("SetProblem");
  Gedim::Output::PrintStatusProgram("SetProblem");

  /// Create domain mesh
  Gedim::Output::PrintGenericMessage("CreateMesh...", true);
  Gedim::Profiler::StartTime("CreateMesh");

  Gedim::MeshMatrices meshData;
  Gedim::MeshMatricesDAO mesh(meshData);

  Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::create_domain_mesh(config, domain, mesh);
  Gedim::MeshUtilities::ComputeCell1DCell2DNeighbours(mesh);

  Gedim::Profiler::StopTime("CreateMesh");
  Gedim::Output::PrintStatusProgram("CreateMesh");

  if (config.ExportFormat()[1] &&
      process.Rank() == 0)
  {
    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, exportVtuFolder, "Domain_Mesh");
    Gedim::Output::PrintGenericMessage(Gedim::Output::MagentaColor + "Mesh is exported in: " + exportVtuFolder +
                                       Gedim::Output::EndColor,
                                       true);
  }

  if (config.ExportFormat()[0] &&
      process.Rank() == 0)
  {
    const std::string exportMeshFolder = exportCsvFolder + "/Mesh";
    Gedim::Output::CreateFolder(exportMeshFolder);

    const Gedim::MeshFromCsvUtilities csv_utilities;
    Gedim::MeshFromCsvUtilities::Configuration csv_configuration;
    csv_configuration.Folder = exportMeshFolder;
    Gedim::MeshDAOExporterToCsv exporter_to_csv(csv_utilities);
    exporter_to_csv.Export(csv_configuration, mesh);
    Gedim::Output::PrintGenericMessage(Gedim::Output::MagentaColor + "Mesh is exported in: " + exportMeshFolder +
                                       Gedim::Output::EndColor,
                                       true);
  }

  Gedim::Output::PrintGenericMessage("SplitMesh...", true);
  Gedim::Profiler::StartTime("SplitMesh");

  const auto partition = Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::split_mesh_among_processes(mesh);

  if (config.ExportFormat()[1])
  {
    const std::string mesh_export_folder = exportVtuFolder + "/" +
                                           "mesh_split" + "/" +
                                           "process_" + std::to_string(process.Rank());
    Gedim::Output::CreateFolder(mesh_export_folder);
    Gedim::External::MeshUtilities::ExportMeshToVTU(mesh, mesh_export_folder, "Domain_Mesh");
    Gedim::Output::PrintGenericMessage(Gedim::Output::MagentaColor +
                                       "Mesh is exported in: " +
                                       exportVtuFolder +
                                       Gedim::Output::EndColor,
                                       false);
  }

  Gedim::Profiler::StopTime("SplitMesh");
  Gedim::Output::PrintStatusProgram("SplitMesh");

  Gedim::Output::PrintGenericMessage("ComputeGeometricProperties...", true);
  Gedim::Profiler::StartTime("ComputeGeometricProperties");

  const auto reference_element_data =
      Polydim::PDETools::LocalSpace_PCC_2D::CreateReferenceElement(config.MethodType(), config.MethodOrder());

  const auto meshGeometricData = Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::create_domain_mesh_geometric_properties(
                                   config,
                                   Polydim::PDETools::LocalSpace_PCC_2D::MeshGeometricDataConfigiguration(reference_element_data),
                                   mesh);

  Gedim::Profiler::StopTime("ComputeGeometricProperties");
  Gedim::Output::PrintStatusProgram("ComputeGeometricProperties");

  /// Initialize Discrete Space
  Gedim::Output::PrintGenericMessage("CreateDiscreteSpace... ", true);
  Gedim::Profiler::StartTime("CreateDiscreteSpace");

  Polydim::PDETools::Mesh::MeshMatricesDAO_mesh_connectivity_data mesh_connectivity_data(mesh);

  Polydim::PDETools::DOFs::DOFsManager dofManager;

  const auto meshDOFsInfo = Polydim::PDETools::LocalSpace_PCC_2D::SetMeshDOFsInfo(reference_element_data, mesh, boundary_info);
  const auto dofs_data = dofManager.CreateDOFs_2D(meshDOFsInfo, mesh_connectivity_data);

  Gedim::Profiler::StopTime("CreateDiscreteSpace");
  Gedim::Output::PrintStatusProgram("CreateDiscreteSpace");

  Gedim::Output::PrintGenericMessage("AssembleSystem...", true);
  Gedim::Profiler::StartTime("AssembleSystem");

  Polydim::examples::Parallel_Elliptic_PCC_2D::Assembler assembler;
  auto assembler_data =
      assembler.Assemble(config, mesh, meshGeometricData, meshDOFsInfo, dofs_data, reference_element_data, *test);

  Gedim::Profiler::StopTime("AssembleSystem");
  Gedim::Output::PrintStatusProgram("AssembleSystem");

  if (dofs_data.NumberDOFs > 0)
  {
    Gedim::Output::PrintGenericMessage("Factorize...", true);
    Gedim::Profiler::StartTime("Factorize");

    Gedim::Eigen_LUSolver solver;
    solver.Initialize(assembler_data.globalMatrixA);

    Gedim::Profiler::StopTime("Factorize");
    Gedim::Output::PrintStatusProgram("Factorize");

    Gedim::Output::PrintGenericMessage("Solve...", true);
    Gedim::Profiler::StartTime("Solve");

    solver.Solve(assembler_data.rightHandSide, assembler_data.solution);

    Gedim::Profiler::StopTime("Solve");
    Gedim::Output::PrintStatusProgram("Solve");
  }

  Gedim::Output::PrintGenericMessage("ComputeErrors...", true);
  Gedim::Profiler::StartTime("ComputeErrors");

  auto post_process_data =
      assembler.PostProcessSolution(config, mesh, meshGeometricData, dofs_data, reference_element_data, assembler_data, *test);

  Gedim::Profiler::StopTime("ComputeErrors");
  Gedim::Output::PrintStatusProgram("ComputeErrors");

  Gedim::Output::PrintGenericMessage("ExportSolutionAndErrors...", true);
  Gedim::Profiler::StartTime("ExportSolutionAndErrors");

  Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::export_solution(config, mesh, dofs_data, assembler_data, post_process_data, exportCsvFolder, exportVtuFolder);

  Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::export_dofs(config,
                                                                              mesh,
                                                                              meshGeometricData,
                                                                              meshDOFsInfo,
                                                                              dofs_data,
                                                                              reference_element_data,
                                                                              assembler_data,
                                                                              post_process_data,
                                                                              exportVtuFolder);

  Gedim::Profiler::StopTime("ExportSolutionAndErrors");
  Gedim::Output::PrintStatusProgram("ExportSolutionAndErrors");

  if (config.ComputeMethodPerformance())
  {

    Gedim::Output::PrintGenericMessage("ComputeMethodPerformance...", true);
    Gedim::Profiler::StartTime("ComputeMethodPerformance");

    const auto performance = assembler.ComputePerformance(config, mesh, meshGeometricData, reference_element_data);
    Polydim::examples::Parallel_Elliptic_PCC_2D::program_utilities::export_performance(config, performance, exportCsvFolder);

    Gedim::Profiler::StopTime("ComputeMethodPerformance");
    Gedim::Output::PrintStatusProgram("ComputeMethodPerformance");
  }

  Gedim::MpiParallelEnvironment::Finalize();

  return EXIT_SUCCESS;
}
