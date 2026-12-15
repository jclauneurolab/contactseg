rule n4biascorr:
    input:
        t1w=inputs["pre_t1w"].path,
    output:
        corrected_t1w=bids(
            root=config["output_dir"],
            suffix="T1w",
            desc="n4",
            datatype="anat",
            session="pre",
            extension=".nii.gz",
            **inputs["pre_t1w"].wildcards,
        ),
    conda:
        "../envs/image_processing.yaml"
    script:
        "../scripts/n4_bias_corr.py"


rule get_registration_matrix:
    input:
        post_ct=inputs["post_ct"].path,
        fixed_t1w=bids(
            root=config["output_dir"],
            suffix="T1w",
            desc="n4",
            datatype="anat",
            session="pre",
            extension=".nii.gz",
            **inputs["pre_t1w"].wildcards,
        ),
    output:
        xfm_slicer=bids(
            root=config["output_dir"],
            datatype="registration",
            desc="from_ct-to_T1w",
            suffix="slicer.mat",
            **inputs["post_ct"].wildcards,
        ),
        xfm_ras=bids(
            root=config["output_dir"],
            datatype="registration",
            desc="from_ct-to_T1w",
            suffix="xfm.txt",
            **inputs["post_ct"].wildcards,
        ),
        out_im=bids(
            root=config["output_dir"],
            datatype="anat",
            session="post",
            space="T1w",
            suffix="ct.nii.gz",
            **inputs["post_ct"].wildcards,
        ),
    conda:
        "../envs/image_processing.yaml"
    params:
        non_interpolated=config["non_interpolated"],
    script:
        "../scripts/registration.py"


if config["manual_reg_matrix"]:

    rule register_ct:
        input:
            in_im=inputs["post_ct"].path,
            ref_im=bids(
                root=config["output_dir"],
                suffix="T1w",
                desc="n4",
                datatype="anat",
                session="pre",
                extension=".nii.gz",
                **inputs["pre_t1w"].wildcards,
            ),
            transform_matrix=get_reg_matrix(),
        output:
            out_im=bids(
                root=config["output_dir"],
                datatype="anat",
                session="post",
                desc="user_registration",
                space="T1w",
                suffix="ct.nii.gz",
                **inputs["post_ct"].wildcards,
            ),
        conda:
            "../envs/image_processing.yaml"
        params:
            non_interpolated=config["non_interpolated"],
        script:
            "../scripts/apply_registration.py"
