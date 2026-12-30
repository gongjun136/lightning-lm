add_library(${PROJECT_NAME}.libs SHARED
        common/nav_state.cc
        common/constant.h
        common/options.cc
        common/params.cc

        io/yaml_io.cc
        io/file_io.cc

        core/lio/eskf.cc
        core/lio/laser_mapping.cc
        core/lio/multi_lidar_fusion.cc
        core/lio/pointcloud_preprocess.cc
        core/backend/backend_pipeline.cc
        core/backend/btc_loop_detector.cc
        core/backend/hierarchical_bundle_adjustment.cc
        core/backend/voxel_bundle_adjustment.cc
        core/backend/third_party/voxel_slam_btc/BTC.cpp
        core/loop_closing/loop_closing.cc

        core/g2p5/g2p5_map.cc
        core/g2p5/g2p5.cc
        core/g2p5/g2p5_subgrid.cc

        core/maps/tiled_map.cc
        core/maps/tiled_map_chunk.cc
        core/maps/map_frame.cc
        core/maps/map_manifest.cc
        core/maps/navigation_map_export.cc

        core/localization/localization_result.cc
        core/localization/pose_covariance.cc
        core/localization/localization_dtc_monitor.cc
        core/localization/btc_relocalizer.cc
        core/localization/kiss_matcher_registration.cc
        core/localization/solid_descriptor.cc
        core/localization/solid_relocalizer.cc
        core/localization/point_to_plane_registration.cc
        core/localization/lidar_loc/lidar_loc.cc
        core/localization/lidar_loc/implement_echo_filter.cc
        core/localization/lidar_loc/sw956e_model.cc
        core/localization/lidar_loc/relocalization_process.cc
        utils/relocalization_channel.cc
        core/localization/lidar_loc/pclomp/ndt_omp.cpp
        core/localization/lidar_loc/pclomp/voxel_grid_covariance_omp.cpp

        core/localization/pose_graph/pgo.cc
        core/localization/pose_graph/pgo_impl.cc
        core/localization/pose_graph/pgo_covariance.cc
        core/localization/pose_graph/pose_extrapolator.cc
        core/localization/localization.cpp

        utils/timer.cc
        utils/compute_budget.cc
        utils/compute_profiling.cc
        utils/online_logging.cc
        utils/causal_trace.cc
        utils/incident_recorder.cc
        utils/match_failure_recorder.cc
        utils/functional_safety_heartbeat.cc
        utils/pointcloud_utils.cc
        utils/thread_scheduling.cc

        ui/pangolin_window.cc
        ui/pangolin_window_impl.cc
        ui/ui_car.cc
        ui/ui_cloud.cc
        ui/ui_trajectory.cc

        core/system/slam.cc
        core/system/loc_system.cc
        core/system/ins_loc_system.cc
        core/navigation/ins_navigation.cc
        core/navigation/ins_cloud.cc
        core/system/sany_localization_output.cc

        wrapper/bag_io.cc
)

ament_target_dependencies(
        ${PROJECT_NAME}.libs
        "rclcpp"
        "std_msgs"
        "geometry_msgs"
        "sensor_msgs"
        "nav_msgs"
        "std_srvs"
        "message_filters"
        "pcl_conversions"
        "tf2_ros"
        "tf2"
        "diagnostic_monitor_interfaces"
        "lightning"
        "geosun_msgs"
        "livox_ros_driver2"
        "cgi430_interfaces"
)
target_include_directories(${PROJECT_NAME}.libs PUBLIC ${GEOGRAPHICLIB_INCLUDE_DIR})
target_include_directories(${PROJECT_NAME}.libs PRIVATE ${PROJECT_BINARY_DIR}/generated)

include_directories(${PROJECT_SOURCE_DIR}/src/core/miao)
add_subdirectory(core/miao)

target_link_libraries(${PROJECT_NAME}.libs
        ${third_party_libs}
        ${PCL_LIBRARIES}
        miao.core
        miao.utils
        ${GEOGRAPHICLIB_LIBRARY}
        OpenSSL::Crypto
)

install(TARGETS ${PROJECT_NAME}.libs miao.core miao.utils
        DESTINATION lib)

if(BUILD_TESTING)
    add_executable(ndt_line_search_test test/ndt_line_search_test.cc)
    target_compile_features(ndt_line_search_test PRIVATE cxx_std_17)
    target_include_directories(ndt_line_search_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/core/localization/lidar_loc/pclomp)
    target_link_libraries(ndt_line_search_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME ndt_line_search_test COMMAND ndt_line_search_test)

    add_executable(ndt_numerical_failure_test test/ndt_numerical_failure_test.cc)
    target_compile_features(ndt_numerical_failure_test PRIVATE cxx_std_17)
    target_include_directories(ndt_numerical_failure_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/core/localization/lidar_loc/pclomp)
    target_link_libraries(ndt_numerical_failure_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME ndt_numerical_failure_test COMMAND ndt_numerical_failure_test)

    add_executable(input_timing_monitor_test test/input_timing_monitor_test.cc)
    add_test(NAME input_timing_monitor_test COMMAND $<TARGET_FILE:input_timing_monitor_test>)
    add_executable(lidar_frame_watchdog_test test/lidar_frame_watchdog_test.cc)
    add_test(NAME lidar_frame_watchdog_test COMMAND $<TARGET_FILE:lidar_frame_watchdog_test>)
    add_executable(radar_input_frame_monitor_test test/radar_input_frame_monitor_test.cc)
    target_link_libraries(radar_input_frame_monitor_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME radar_input_frame_monitor_test COMMAND $<TARGET_FILE:radar_input_frame_monitor_test>)
    add_executable(match_failure_recorder_test test/match_failure_recorder_test.cc utils/match_failure_recorder.cc utils/thread_scheduling.cc)
    target_include_directories(match_failure_recorder_test PRIVATE ${PROJECT_BINARY_DIR}/generated)
    target_link_libraries(match_failure_recorder_test ${PCL_LIBRARIES} yaml-cpp glog OpenSSL::Crypto)
    add_test(NAME match_failure_recorder_test COMMAND $<TARGET_FILE:match_failure_recorder_test>)
    add_executable(incident_recorder_test test/incident_recorder_test.cc utils/incident_recorder.cc)
    ament_target_dependencies(incident_recorder_test rclcpp rosbag2_cpp sensor_msgs std_msgs)
    target_link_libraries(incident_recorder_test yaml-cpp glog)
    add_test(NAME incident_recorder_test COMMAND $<TARGET_FILE:incident_recorder_test>)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME match_failure_birdseye_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_match_failure_birdseye.py)
    add_test(NAME diagnose_localization_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_diagnose_localization.py)
    # Synthetic scorer tests only. Field MCAPs stay outside the source checkout.
    add_test(NAME localization_regression_gate_test
        COMMAND ${Python3_EXECUTABLE} -s ${PROJECT_SOURCE_DIR}/scripts/localization_regression/test_regression.py)
    add_test(NAME release_gate_test
        COMMAND ${Python3_EXECUTABLE} -s ${PROJECT_SOURCE_DIR}/scripts/localization_regression/test_release_gate.py)
    add_test(NAME recording_suite_test
        COMMAND ${Python3_EXECUTABLE} -B -s ${PROJECT_SOURCE_DIR}/scripts/recording/tests/test_recording_suite.py)
    add_test(NAME diagnostic_summary_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_diagnostic_summary.py)
    add_test(NAME radar_input_diagnostics_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_radar_input_diagnostics.py)
    add_test(NAME localization_log_language_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_localization_log_events.py)
    add_test(NAME localization_interface_progress_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_check_runtime_interfaces.py)
    add_test(NAME diagnostic_contract_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/check_diagnostic_contract.py)
    if(NOT CMAKE_CROSSCOMPILING)
        add_test(NAME sany_localization_deploy_test
            COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/deploy/test_deploy.py)
        add_test(NAME arm64_release_tools_test
            COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/arm64/test_release.py)
    add_test(NAME wheel_packages_test
            COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/arm64/test_wheel_packages.py)
        add_test(NAME sany_lidar_launcher_test
            COMMAND ${CMAKE_COMMAND} -E env "LIGHTNING_TEST_MAP_MANIFEST_TOOL=$<TARGET_FILE:export_map_manifest>"
                ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_sany_lidar_launcher.py)
    endif()
    add_test(NAME online_logging_slow_sink_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_online_logging.py)
    add_test(NAME compute_profile_evidence_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_compute_profile_report.py)
    add_test(NAME causal_trace_order_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_causal_trace.py)
    add_executable(heartbeat_dtc_test test/heartbeat_dtc_test.cc utils/functional_safety_heartbeat.cc
        core/localization/localization_dtc_monitor.cc)
    ament_target_dependencies(heartbeat_dtc_test rclcpp diagnostic_monitor_interfaces)
    add_test(NAME heartbeat_dtc_test COMMAND $<TARGET_FILE:heartbeat_dtc_test>)
    add_executable(sany_implement_angles_wire_test test/sany_implement_angles_wire_test.cc)
    ament_target_dependencies(sany_implement_angles_wire_test rclcpp geosun_msgs diagnostic_monitor_interfaces)
    add_test(NAME sany_implement_angles_wire_test COMMAND $<TARGET_FILE:sany_implement_angles_wire_test>)

    add_executable(sw956e_model_test test/sw956e_model_test.cc)
    target_link_libraries(sw956e_model_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME sw956e_model_test COMMAND $<TARGET_FILE:sw956e_model_test>)

    add_executable(implement_fusion_test test/implement_fusion_test.cc)
    target_link_libraries(implement_fusion_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME implement_fusion_test COMMAND $<TARGET_FILE:implement_fusion_test>)

    add_executable(implement_echo_filter_test test/implement_echo_filter_test.cc)
    target_link_libraries(implement_echo_filter_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME implement_echo_filter_test COMMAND $<TARGET_FILE:implement_echo_filter_test>)

    add_executable(tracking_gravity_policy_test test/tracking_gravity_policy_test.cc)
    add_test(NAME tracking_gravity_policy_test COMMAND $<TARGET_FILE:tracking_gravity_policy_test>)
    add_test(NAME diagnostic_history_layout_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_diagnostic_history_layout.py)
    add_test(NAME tracking_gravity_diagnostics_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_tracking_gravity_diagnostics.py)
    add_test(NAME static_hold_diagnostics_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_static_hold_diagnostics.py)
    add_test(NAME relocalization_acceptance_diagnostics_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_relocalization_acceptance_diagnostics.py)
    add_executable(tracking_overlap_policy_test test/tracking_overlap_policy_test.cc)
    add_test(NAME tracking_overlap_policy_test COMMAND $<TARGET_FILE:tracking_overlap_policy_test>)
    add_test(NAME overlap_diagnostics_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_overlap_diagnostics.py)
    add_test(NAME overlap_integration_test COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_overlap_integration.py)
    add_executable(translation_evidence_test test/translation_evidence_test.cc)
    add_test(NAME translation_evidence_test COMMAND $<TARGET_FILE:translation_evidence_test>)
    add_test(NAME translation_diagnostics_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_translation_diagnostics.py)
    add_executable(localization_dtc_test test/localization_dtc_test.cc)
    target_link_libraries(localization_dtc_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME localization_dtc_test COMMAND $<TARGET_FILE:localization_dtc_test>)
    add_test(NAME localization_dtc_sany_config_test COMMAND $<TARGET_FILE:localization_dtc_test>
        ${PROJECT_SOURCE_DIR}/config/sany/localization.yaml)
    add_executable(radar_dtc_state_test test/radar_dtc_state_test.cc)
    ament_target_dependencies(radar_dtc_state_test livox_ros_driver2)
    target_link_libraries(radar_dtc_state_test yaml-cpp)
    add_test(NAME radar_dtc_state_test COMMAND $<TARGET_FILE:radar_dtc_state_test>)
    add_executable(world_pcd_export_test test/world_pcd_export_test.cc)
    target_link_libraries(world_pcd_export_test ${PCL_LIBRARIES})
    add_test(NAME world_pcd_export_test COMMAND $<TARGET_FILE:world_pcd_export_test>)

    add_executable(imu_qos_test test/imu_qos_test.cc)
    ament_target_dependencies(imu_qos_test rclcpp)
    target_link_libraries(imu_qos_test yaml-cpp glog)
    add_test(NAME imu_qos_test COMMAND $<TARGET_FILE:imu_qos_test>
        ${PROJECT_SOURCE_DIR}/config/sany/localization.yaml)

    add_executable(sany_wheel_speed_wire_test test/sany_wheel_speed_wire_test.cc)
    ament_target_dependencies(sany_wheel_speed_wire_test rclcpp geosun_msgs)
    add_test(NAME sany_wheel_speed_wire_test COMMAND $<TARGET_FILE:sany_wheel_speed_wire_test>)

    add_executable(ins_navigation_test test/ins_navigation_test.cc)
    target_link_libraries(ins_navigation_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME ins_navigation_test COMMAND $<TARGET_FILE:ins_navigation_test>)

    add_executable(lidar_tracking_health_test test/lidar_tracking_health_test.cc)
    target_link_libraries(lidar_tracking_health_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME lidar_tracking_health_test COMMAND $<TARGET_FILE:lidar_tracking_health_test>)

    add_executable(relocalization_evidence_test test/relocalization_evidence_test.cc)
    target_link_libraries(relocalization_evidence_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME relocalization_evidence_test COMMAND $<TARGET_FILE:relocalization_evidence_test>)
    foreach(validation_test regional_geometry_test motion_reachability_test)
        add_executable(${validation_test} test/${validation_test}.cc)
        add_test(NAME ${validation_test} COMMAND $<TARGET_FILE:${validation_test}>)
    endforeach()
    add_executable(relocalization_confirmation_test test/relocalization_confirmation_test.cc)
    target_link_libraries(relocalization_confirmation_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME relocalization_confirmation_test COMMAND $<TARGET_FILE:relocalization_confirmation_test>)

    add_executable(imu_stationarity_test test/imu_stationarity_test.cc)
    target_link_libraries(imu_stationarity_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME imu_stationarity_test COMMAND $<TARGET_FILE:imu_stationarity_test>)

    add_executable(recovery_odometry_test test/recovery_odometry_test.cc)
    target_link_libraries(recovery_odometry_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME recovery_odometry_test COMMAND $<TARGET_FILE:recovery_odometry_test>)

    add_executable(eskf_update_velocity_gate_test test/eskf_update_velocity_gate_test.cc)
    target_link_libraries(eskf_update_velocity_gate_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(nav_state_eskf_model_test test/nav_state_eskf_model_test.cc)
    target_link_libraries(nav_state_eskf_model_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(multi_lidar_fusion_test test/multi_lidar_fusion_test.cc)
    target_link_libraries(multi_lidar_fusion_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(rear_axle_pose_test test/rear_axle_pose_test.cc)
    target_link_libraries(rear_axle_pose_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(sany_localization_output_test test/sany_localization_output_test.cc)
    target_link_libraries(sany_localization_output_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(published_tum_writer_test test/published_tum_writer_test.cc)
    target_link_libraries(published_tum_writer_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(pointcloud_preprocess_test test/pointcloud_preprocess_test.cc)
    target_link_libraries(pointcloud_preprocess_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(voxel_bundle_adjustment_test test/voxel_bundle_adjustment_test.cc)
    target_link_libraries(voxel_bundle_adjustment_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(btc_loop_detector_test test/btc_loop_detector_test.cc)
    target_link_libraries(btc_loop_detector_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(localization_pgo_test test/localization_pgo_test.cc)
    target_link_libraries(localization_pgo_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(solid_descriptor_test test/solid_descriptor_test.cc)
    target_link_libraries(solid_descriptor_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(solid_loop_detector_test test/solid_loop_detector_test.cc)
    target_link_libraries(solid_loop_detector_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(solid_relocalizer_transform_test test/solid_relocalizer_transform_test.cc)
    target_link_libraries(solid_relocalizer_transform_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(point_to_plane_registration_test test/point_to_plane_registration_test.cc)
    target_link_libraries(point_to_plane_registration_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(kiss_matcher_registration_test test/kiss_matcher_registration_test.cc)
    target_link_libraries(kiss_matcher_registration_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(async_message_process_test test/async_message_process_test.cc)
    target_link_libraries(async_message_process_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(loop_closing_async_test test/loop_closing_async_test.cc)
    target_link_libraries(loop_closing_async_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(map_frame_test test/map_frame_test.cc)
    target_link_libraries(map_frame_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(map_dtc_test test/map_dtc_test.cc)
    target_link_libraries(map_dtc_test ${PROJECT_NAME}.libs ${third_party_libs})
    add_test(NAME map_dtc_test COMMAND $<TARGET_FILE:map_dtc_test>)
    add_executable(map_manifest_test test/map_manifest_test.cc)
    target_link_libraries(map_manifest_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(navigation_map_export_test test/navigation_map_export_test.cc)
    target_link_libraries(navigation_map_export_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(localization_input_locking_test test/localization_input_locking_test.cc)
    target_link_libraries(localization_input_locking_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(compute_profiling_test test/compute_profiling_test.cc)
    target_link_libraries(compute_profiling_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(compute_budget_test test/compute_budget_test.cc)
    target_link_libraries(compute_budget_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(thread_scheduling_test test/thread_scheduling_test.cc)
    target_link_libraries(thread_scheduling_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(laser_mapping_projection_test test/laser_mapping_projection_test.cc)
    target_link_libraries(laser_mapping_projection_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(laser_mapping_timing_test test/laser_mapping_timing_test.cc)
    target_link_libraries(laser_mapping_timing_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_executable(debug_event_test test/debug_event_test.cc)
    target_link_libraries(debug_event_test ${PROJECT_NAME}.libs ${third_party_libs})

    add_test(NAME eskf_update_velocity_gate_test COMMAND $<TARGET_FILE:eskf_update_velocity_gate_test>)
    add_test(NAME nav_state_eskf_model_test COMMAND $<TARGET_FILE:nav_state_eskf_model_test>)
    add_test(NAME multi_lidar_fusion_test COMMAND $<TARGET_FILE:multi_lidar_fusion_test>)
    add_test(NAME rear_axle_pose_test COMMAND $<TARGET_FILE:rear_axle_pose_test>)
    add_test(NAME sany_localization_output_test COMMAND $<TARGET_FILE:sany_localization_output_test>)
    add_test(NAME published_tum_writer_test COMMAND $<TARGET_FILE:published_tum_writer_test>)
    add_test(NAME pointcloud_preprocess_test COMMAND $<TARGET_FILE:pointcloud_preprocess_test>)
    add_test(NAME voxel_bundle_adjustment_test COMMAND $<TARGET_FILE:voxel_bundle_adjustment_test>)
    add_test(NAME btc_loop_detector_test COMMAND $<TARGET_FILE:btc_loop_detector_test>)
    add_test(NAME localization_pgo_test COMMAND $<TARGET_FILE:localization_pgo_test>)
    add_test(NAME solid_descriptor_test COMMAND $<TARGET_FILE:solid_descriptor_test>)
    add_test(NAME solid_loop_detector_test COMMAND $<TARGET_FILE:solid_loop_detector_test>)
    add_test(NAME solid_relocalizer_transform_test COMMAND $<TARGET_FILE:solid_relocalizer_transform_test>)
    add_test(NAME point_to_plane_registration_test COMMAND $<TARGET_FILE:point_to_plane_registration_test>)
    add_test(NAME kiss_matcher_registration_test COMMAND $<TARGET_FILE:kiss_matcher_registration_test>)
    add_test(NAME async_message_process_test COMMAND $<TARGET_FILE:async_message_process_test>)
    add_test(NAME loop_closing_async_test COMMAND $<TARGET_FILE:loop_closing_async_test>)
    set_tests_properties(loop_closing_async_test PROPERTIES TIMEOUT 30)
    add_test(NAME map_frame_test COMMAND $<TARGET_FILE:map_frame_test>)
    add_test(NAME map_manifest_test COMMAND $<TARGET_FILE:map_manifest_test>)
    add_test(NAME navigation_map_export_test COMMAND $<TARGET_FILE:navigation_map_export_test>)
    add_test(NAME localization_input_locking_test COMMAND $<TARGET_FILE:localization_input_locking_test>)
    add_test(NAME compute_profiling_test COMMAND $<TARGET_FILE:compute_profiling_test>)
    add_test(NAME compute_budget_test COMMAND $<TARGET_FILE:compute_budget_test>)
    add_test(NAME verify_localization_affinity_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_verify_localization_affinity.py)
    add_test(NAME orin_cpu_setup_test
        COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/scripts/test_orin_isolation_config.py)
    add_test(NAME thread_scheduling_test COMMAND $<TARGET_FILE:thread_scheduling_test>)
    add_test(NAME laser_mapping_projection_test COMMAND $<TARGET_FILE:laser_mapping_projection_test>)
    add_test(NAME laser_mapping_timing_test COMMAND $<TARGET_FILE:laser_mapping_timing_test>)
    add_test(NAME debug_event_test COMMAND $<TARGET_FILE:debug_event_test>)
    add_test(NAME debug_event_language_test
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/test_debug_event_language.py)
endif()

add_subdirectory(app)
