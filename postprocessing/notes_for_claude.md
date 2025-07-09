simulation config not being used properly. all those config fields are not actually being set. should we just keep all of that in the model definer instead? That might be easier and slimmer. We just need to clearly point to that in the config somehow.
Trim down to essentials, to avoid too much complexity.
not sure if biomarker vs sensitivity analysis is the right split. I think
it can be used as either without splitting like this - it doesn't really add anything to split it like that. Remove that aspect, I think - it can be used for biomarkers, VP, sensitivity, etc, but I don't think that is something we need to encode into the config.
new PSA_PRCC so we don't have legacy structure
chill out on all the analytics and reports and printing. some of it is helpful, but it is starting to feel quite overwhelming.
don't need to do v2, v3 etc of files. maybe commit what we have into version control and then can just overwrite without losing history.
would probably be useful to have all necessary PSA scripts in a subfolder in postprocessing.

should the 'calculated' variables have their calculation configured right at initialization?
PSA_post_wrapper - don't need to wrap that right now. need to implement actual extraction. Not even sure what post is doing, honestly.
biomarker config in its own file
